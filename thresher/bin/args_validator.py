"""Input validation functions for THRESHER"""
import os
import pandas as pd
import time
import re
import yaml
from thresher.bin.parse_genome_name import parse_genome_name
from thresher.bin.as_bool import as_bool

class ValidationError(Exception):
    """Validation error"""
    pass

# Pinned AMRFinderPlus database release inside the Bakta database.
# rules/bakta_db.smk imports these two values, so change them only here, and together with
# the ncbi-amrfinderplus version pinned in envs/bakta.yaml.
AMRFINDER_DB_VERSION = "2025-07-16.1"
AMRFINDER_DB_FORMAT = "4.0"

def validate_bakta_db(args):
    """Validate --bakta_db_path and --bakta_db_type for the modes that run Bakta (full, new-full).

    A Bakta database that THRESHER downloads is pinned to AMRFINDER_DB_VERSION by rules/bakta_db.smk.
    A provided Bakta database is used as-is, so its AMRFinderPlus database must already be that release.
    """
    default_db_dir = os.path.join(args.output, "bakta_db")

    if not args.bakta_db_path:
        print(f"Bakta database path not provided. Bakta database will be downloaded to {default_db_dir}")
        args.bakta_db_path = "None"
    else:
        args.bakta_db_path = os.path.abspath(args.bakta_db_path)
        bakta_db_file = os.path.join(args.bakta_db_path, "bakta.db")
        if not os.path.exists(bakta_db_file):
            print(f"Bakta database file not found in the provided bakta_db_path: {bakta_db_file}")
            print(f"Bakta database will be downloaded to {default_db_dir}")
            args.bakta_db_path = "None"
        else:
            print(f"Bakta database file found at: {bakta_db_file}")
            # Bakta runs AMRFinderPlus with --database <bakta_db>/amrfinderplus-db/latest
            amrfinder_db_root = os.path.join(args.bakta_db_path, "amrfinderplus-db")
            amrfinder_version_file = os.path.join(amrfinder_db_root, "latest", "version.txt")
            if os.path.isfile(amrfinder_version_file):
                with open(amrfinder_version_file) as version_handle:
                    amrfinder_db_version_found = version_handle.read().strip()
                amrfinder_db_problem = f"contains AMRFinderPlus database {amrfinder_db_version_found}"
            else:
                amrfinder_db_version_found = None
                amrfinder_db_problem = f"has no AMRFinderPlus database ({amrfinder_version_file} not found)"

            if amrfinder_db_version_found != AMRFINDER_DB_VERSION:
                release_url = ("https://ftp.ncbi.nlm.nih.gov/pathogen/Antimicrobial_resistance/AMRFinderPlus/database/"
                               f"{AMRFINDER_DB_FORMAT}/{AMRFINDER_DB_VERSION}/")
                release_dir = os.path.join(amrfinder_db_root, AMRFINDER_DB_VERSION)
                raise ValidationError(
                    f"The provided Bakta database {amrfinder_db_problem}, "
                    f"but THRESHER requires AMRFinderPlus database {AMRFINDER_DB_VERSION} (format {AMRFINDER_DB_FORMAT}).\n"
                    "Either omit --bakta_db_path so THRESHER downloads a Bakta database with the pinned release, "
                    f"or install the pinned release into {amrfinder_db_root} (amrfinder_index comes with AMRFinderPlus):\n"
                    f"  wget -r -l1 -np -nd -e robots=off -R 'index.html*' -P {release_dir} {release_url}\n"
                    f"  amrfinder_index {release_dir}\n"
                    f"  ln -sfn {AMRFINDER_DB_VERSION} {os.path.join(amrfinder_db_root, 'latest')}"
                )
            print(f"AMRFinderPlus database in the provided Bakta database: {amrfinder_db_version_found} (matches the pinned release)")

    if not args.bakta_db_type:
        print("Bakta database type not provided, using default 'full'")
        args.bakta_db_type = "full"
    elif args.bakta_db_type not in {"full", "light"}:
        print("Unsupported Bakta database type, using default 'full'")
        args.bakta_db_type = "full"
# Validate the function argument
def validate_function(args):
    """Validate the function argument"""
    valid_modes = {"full", "redo-endpoint", "new-snps", "new-full", "cladebreaker-off"}
    if args.command not in valid_modes:
        raise ValidationError(f"Mode must be one of: {', '.join(valid_modes)}")
# Validate arguments for full-pipeline mode
def validate_full(args):
    """Validate the arguments used in full-pipeline function"""
    
    # Check input file
    if not os.path.exists(args.metadata):
        raise ValidationError(f"Input file not found: {args.metadata}")

    input_df = pd.read_csv(args.metadata, header=None, sep="\t")
    
    if input_df.shape[1] not in [3, 5]:
        raise ValidationError("Input file must have 3 or 5 columns")
    if input_df.shape[1] == 3:
        input_df[4] = None
        input_df[5] = None
    input_df.columns = ["genome_name", "accession", "genome_path", "patient_id", "collection_date"]
    # Check genome_name 
    # If pure number, return the error
    if input_df["genome_name"].apply(lambda x: str(x).isdigit()).any():
        raise ValidationError("Genome name cannot be pure number. Please provide genome names that are not pure numbers to ensure proper parsing and analysis.")
    
    # Coerce boolean-like flags to real bools (they can arrive as strings via config passthrough).
    # None = flag omitted -> default True (matches the previous fallback behavior).
    args.epi_mode = True if args.epi_mode is None else as_bool(args.epi_mode)
    args.use_cladebreaker = True if args.use_cladebreaker is None else as_bool(args.use_cladebreaker)

    # Check if there is space in the genome_name column
    # if so, parse the genome_name
    # Parse genome names with invalid characters
    for row_index, name_entry in enumerate(input_df["genome_name"]):
        sanitized = parse_genome_name(name_entry)
        if sanitized != name_entry:
            print(f"Warning: Genome name '{name_entry}' contains invalid characters, renamed to '{sanitized}'")
            input_df.at[row_index, "genome_name"] = sanitized
    # use the absolute path for genome_path
    input_df["genome_path"] = input_df["genome_path"].apply(lambda x: os.path.abspath(x))
    if input_df.shape[0] < 4:
        raise ValidationError("At least 4 genomes required for analysis")
    if input_df["accession"].isnull().any():
        raise ValidationError("Accession column contains missing values. If you don't have GenBank accession, please use 'new'(all lower case)")
    
    # Recursively check if genome files exist otherwise snakemake will fail right away
    for genome_path in input_df["genome_path"]:
        if not os.path.exists(genome_path):
            raise ValidationError(f"Genome file not found: {genome_path}")
        
    # Ensure no duplicate genome names
    if input_df["genome_name"].duplicated().any():
        raise ValidationError("Duplicate genome names found in the input file. Please ensure all genome names are unique.")
    # Ensure no duplicate genome paths
    if input_df["genome_path"].duplicated().any():
        raise ValidationError("Duplicate genome paths found in the input file. Please ensure all genome paths are unique.")
    
    # Print info about number of genomes and patient IDs if applicable
    print(f"Input file read successfully. Number of genomes: {input_df.shape[0]}")
    if not args.epi_mode:
        print("Epi mode disabled. Clusters will not be determined.")
    else:
        patient_missing = input_df["patient_id"].isnull().any()
        date_missing = input_df["collection_date"].isnull().any()
        # Check if patient_id column is provided if full analysis mode is selected
        # If any patient_id is missing, disable epi mode and print a warning message
        if patient_missing:
            print("Patient ID is not complete. Disabling epi mode and no clusters will be determined.")
            args.epi_mode = False
        else:
            unique_patient_count = input_df['patient_id'].nunique(dropna=True)
            print(f"Number of unique patient IDs: {unique_patient_count}")
        
        # Check collection_date column, if any collection_date is missing, disable epi mode
        if date_missing:
            print("Collection date column contains missing values. Disabling epi mode and no clusters will be determined.")
            args.epi_mode = False
        else:
            unique_collection_date_count = input_df['collection_date'].nunique(dropna=True)
            print(f"Number of unique collection dates: {unique_collection_date_count}")
        
        if not patient_missing and not date_missing:
            print("Both patient ID and collection date columns are complete. Transmission clusters will be determined.")
    # Check prefix
    if not args.prefix:
        args.prefix = time.strftime("%Y_%m_%d_%H%M%S")
        print(f"Prefix not provided, using default prefix: current timestamp in the format of YYYY_MM_DD_HHMMSS, which is {args.prefix}")
    
    # Check output directory
    if not args.output:
        print(f"Output directory not provided, creating a directory named 'thresher_full_output_{args.prefix} under current working directory({os.getcwd()}) as output directory")
        args.output = os.path.abspath(os.path.join(os.getcwd(), f"thresher_full_output_{args.prefix}"))

    if not os.path.exists(args.output):
        print(f"Output directory {args.output} does not exist, creating it.")
        os.makedirs(args.output)
        args.output = os.path.abspath(args.output)

    # Check conda prefix
    if not args.conda_prefix:
        print(f"Conda environment path not provided, using default path: {args.output}/conda_envs_{args.prefix}")
        args.conda_prefix = os.path.abspath(f"{args.output}/conda_envs_{args.prefix}")

    # Check species
    if not args.species:
        raise ValidationError("Species must be provided")
    elif args.species not in {"sau", "sepi", "cdiff", "kp", "ecoli"}:
        raise ValidationError(f"Species must be one of: sau, sepi, cdiff, kp, ecoli")

    # Check whatsgnu_db_path
    if not args.whatsgnu_db_path:
        print(f"WhatsGNU database path not provided. WhatsGNU database will be downloaded to {args.output}/whatsgnu/db")
        args.whatsgnu_db_path = "None"
    else:
        # Check if the file exists in the provided whatsgnu_db_path)
        if not os.path.exists(args.whatsgnu_db_path):
            print(f"WhatsGNU database file not found in the provided whatsgnu_db_path: {args.whatsgnu_db_path}")
            print(f"WhatsGNU database will be downloaded to {args.output}/whatsgnu/db")
            args.whatsgnu_db_path = "None"
        else:
            print(f"WhatsGNU database file found at: {args.whatsgnu_db_path}")

    # Check bakta_db_path, bakta_db_type and the AMRFinderPlus database inside a provided Bakta database
    validate_bakta_db(args)

    # SNP coverage threshold
    if not args.snp_coverage_threshold:
        print("SNP coverage threshold not provided, using default threshold of 80")
        args.snp_coverage_threshold = 80
    elif args.snp_coverage_threshold < 0 or args.snp_coverage_threshold > 100:
        print("SNP coverage threshold must be between 0 and 100, using default threshold of 80")
        args.snp_coverage_threshold = 80
    # Check core gene threshold
    if not args.core_threshold:
        print("Core gene threshold not provided, using default threshold of 0.95")
        args.core_threshold = 0.95
    elif args.core_threshold <= 0.0 or args.core_threshold > 1.0:
        print("Core gene threshold must be between 0.0 and 1.0, using default threshold of 0.95")
        args.core_threshold = 0.95

    # Check core bootstrap method
    if not args.core_bootstrap_method or args.core_bootstrap_method not in {"ultrafast", "nonparametric"}:
        print("Unsupported core bootstrap method, using default method 'ultrafast'")
        args.core_bootstrap_method = "ultrafast"

    # Check core bootstrap number
    if not args.core_bootstrap_number:
        if args.core_bootstrap_method == "ultrafast":
            print("Core bootstrap number not provided, using default 1000 replicates for ultrafast method")
            args.core_bootstrap_number = 1000
        elif args.core_bootstrap_method == "nonparametric":
            print("Core bootstrap number not provided, using default 100 replicates for standard nonparametric method")
            args.core_bootstrap_number = 100
        
    # Check group bootstrap method
    if not args.group_bootstrap_method or args.group_bootstrap_method not in {"ultrafast", "nonparametric"}:
        print("Unsupported group bootstrap method, using default method 'ultrafast'")
        args.group_bootstrap_method = "ultrafast"
    
    # Check group bootstrap number
    if not args.group_bootstrap_number:
        if args.group_bootstrap_method == "ultrafast":
            print("Group bootstrap number not provided, using default 1000 replicates for ultrafast method")
            args.group_bootstrap_number = 1000
        elif args.group_bootstrap_method == "nonparametric":
            print("Group bootstrap number not provided, using default 100 replicates for standard nonparametric method")
            args.group_bootstrap_number = 100
    
    # Check the value of threshold_ceiling
    if type(args.threshold_ceiling) is not int:
        print("Threshold ceiling(--threshold_ceiling) must be a positive integer, using default 500")
        args.threshold_ceiling = 500
    if not args.threshold_ceiling:
        print("Threshold ceiling(--threshold_ceiling) not provided, using default 500")
        args.threshold_ceiling = 500
    elif args.threshold_ceiling < 0:
        print("Threshold ceiling(--threshold_ceiling) must be a positive integer, using default 500")
        args.threshold_ceiling = 500
    # Check the value of threshold_floor
    if type(args.threshold_floor) is not int:
        print("Threshold floor(--threshold_floor) must be a positive integer, using default 5")
        args.threshold_floor = 5
    if not args.threshold_floor:
        print("Threshold floor(--threshold_floor) not provided, using default 5")
        args.threshold_floor = 5
    elif args.threshold_floor < 0:
        print("Threshold floor(--threshold_floor) must be a positive integer, using default 5")
        args.threshold_floor = 5
    # Check the relationship between threshold_floor and threshold_ceiling
    if args.threshold_floor >= args.threshold_ceiling:
        print("Threshold floor must be smaller than threshold ceiling. Using default threshold floor of 5 and threshold ceiling of 500")
        args.threshold_floor = 5
        args.threshold_ceiling = 500
    
    # Check the value of singleton_threshold
    if type(args.singleton_threshold) is not int:
        print("Singleton SNP distance threshold(--singleton_threshold) must be a positive integer, using default 100")
        args.singleton_threshold = 100
    if not args.singleton_threshold:
        print("Singleton SNP distance threshold(--singleton_threshold) not provided, using default 100")
        args.singleton_threshold = 100
    elif args.singleton_threshold < 0:
        print("Singleton SNP distance threshold(--singleton_threshold) must be a positive integer, using default 100")
        args.singleton_threshold = 100

    # Check the value of correction_bootstrap
    if type(args.correction_bootstrap) is not int:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) must be an integer between 0 and 100, using default 0")
        args.correction_bootstrap = 0
    if not args.correction_bootstrap:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) not provided, using default 0")
        args.correction_bootstrap = 0
    elif args.correction_bootstrap < 0 or args.correction_bootstrap > 100:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) must be between 0 and 100, using default 0")
        args.correction_bootstrap = 0
    
    # Check endpoint method
    if args.endpoint not in {"plateau", "peak", "discrepancy", "public"}:
        print("Unsupported endpoint method, using default method 'plateau'")
        args.endpoint = "plateau"
    
    if args.endpoint == "plateau" and not args.plateau_length:
        print("Plateau length not provided, using default length of 15")
        args.plateau_length = 15
    
    # Check if plateau length is a positive integer
    elif args.endpoint == "plateau":
        if type(args.plateau_length) is not int or args.plateau_length < 1:
            print("Plateau length must be a positive integer, using default length of 15")
            args.plateau_length = 15

    # Check threads, if not provided, use 1 thread
    if not args.threads:
        print("Thread number not provided or invalid, using 1 thread")
        args.threads = 1
    elif args.threads < 1:
        print("Thread number must be a positive integer, using 1 thread")
        args.threads = 1
    elif args.threads > os.cpu_count():
        print(f"Thread number exceeds available threads ({os.cpu_count()}), using 1 thread")
        args.threads = 1
# Validate arguments for redo-endpoint mode
def validate_redo_endpoint(args):
    """Validate the arguments used in redo-endpoint function"""
    # Check Original metadata file (Original input file used in full-pipeline mode)
    if not os.path.exists(args.original_metadata):
        raise ValidationError(f"Input file not found: {args.original_metadata}")
    
    original_metadata_df = pd.read_csv(args.original_metadata, header=None, sep="\t")
    original_metadata_df.columns = ["genome_name", "accession", "genome_path", "patient_id", "collection_date"]
    original_metadata_df["genome_path"] = original_metadata_df["genome_path"].apply(lambda x: os.path.abspath(x))
    if original_metadata_df.shape[1] != 5:
        raise ValidationError("Input file must have 5 columns")
    if original_metadata_df["genome_name"].apply(lambda x: str(x).isdigit()).any():
        raise ValidationError("Genome name cannot be pure number. Please provide genome names that are not pure numbers to ensure proper parsing and analysis.")
    # Check if there is space in the genome_name column
    # if so, parse the genome_name
    # Parse genome names with invalid characters
    for row_index, name_entry in enumerate(original_metadata_df["genome_name"]):
        sanitized = parse_genome_name(name_entry)
        if sanitized != name_entry:
            print(f"Warning: Genome name '{name_entry}' contains invalid characters, renamed to '{sanitized}'")
            original_metadata_df.at[row_index, "genome_name"] = sanitized
    # Check the exisiting THRESHER directory
    if not args.thresher_output or not os.path.exists(args.thresher_output):
        raise ValidationError("Existing THRESHER output directory not found")
    else:
        # Get absolute path
        args.thresher_output =  os.path.abspath(args.thresher_output)
        # Look for peak_strains.RDS, plateau_strains.RDS, public_strains.RDS, and discrepancy_strains.RDS within the existing THRESHER directory
        thresher_output = {
            "peak": os.path.join(args.thresher_output, "thresher", "output", "peak_strains.RDS"),
            "plateau": os.path.join(args.thresher_output, "thresher", "output", "plateau_strains.RDS"),
            "public": os.path.join(args.thresher_output, "thresher", "output", "public_strains.RDS"),
            "discrepancy": os.path.join(args.thresher_output, "thresher", "output", "discrepancy_strains.RDS")
        }
        # Only 4 files all exist can proceed
        if not all(os.path.exists(f) for f in thresher_output.values()):
            missing_files = [f for f in thresher_output.values() if not os.path.exists(f)]
            raise ValidationError(f"Missing THRESHER output files: {', '.join(missing_files)}")
        else:
            print(f"Existing THRESHER output directory found: {args.thresher_output}")
    # Check endpoint method
    # Available options: {plateau, peak, discrepancy, public}
    if args.endpoint not in {"plateau", "peak", "discrepancy", "public"}:
        print("Unsupported endpoint method, using default method 'plateau'")
        args.endpoint = "plateau"

    # Check plateau length
    # Not provided: reuse plateau_strains.RDS from the existing THRESHER run
    # Provided: recompute plateau strains from the existing thresher_input.RDS with the new plateau length
    args.singleton_threshold = None
    if args.plateau_length is not None and args.endpoint != "plateau":
        print(f"Plateau length(--plateau_length) is only used when endpoint method is 'plateau', ignoring it for endpoint method '{args.endpoint}'")
        args.plateau_length = None
    elif args.plateau_length is not None:
        if args.plateau_length < 1:
            raise ValidationError("Plateau length(--plateau_length) must be a positive integer")
        thresher_input_rds = os.path.join(args.thresher_output, "thresher", "input", "thresher_input.RDS")
        if not os.path.exists(thresher_input_rds):
            raise ValidationError(f"Recomputing plateau strains with a new plateau length requires {thresher_input_rds}, which was not found")
        # The plateau method needs the singleton threshold of the existing THRESHER run
        args.singleton_threshold = previous_singleton_threshold(args.thresher_output)
        if args.singleton_threshold is None:
            print(f"Singleton SNP distance threshold of the existing THRESHER run not found in {os.path.join(args.thresher_output, 'config')}, using default 100")
            args.singleton_threshold = 100
        else:
            print(f"Using singleton SNP distance threshold of the existing THRESHER run: {args.singleton_threshold}")
        print(f"Plateau strains will be recomputed with plateau length {args.plateau_length}")
    elif args.endpoint == "plateau":
        print("Plateau length(--plateau_length) not provided, reusing the plateau strains of the existing THRESHER run")

    # Check prefix
    if not args.prefix:
        print("Prefix not provided, using default prefix: current timestamp in the format of YYYY_MM_DD_HHMMSS")
        args.prefix = time.strftime("%Y_%m_%d_%H%M%S")
    # Check conda prefix
    if not args.conda_prefix:
        print(f"Conda environment path not provided, using default path: {args.thresher_output}/conda_envs_{args.prefix}")
        args.conda_prefix = os.path.abspath(f"{args.thresher_output}/conda_envs_{args.prefix}")   

    # Check output directory
    if not args.output:
        print(f"Output directory not provided, creating a directory named 'thresher_redo_endpoint_output_{args.prefix}' under current working directory({os.getcwd()}) as output directory")
        args.output = os.path.abspath(os.path.join(os.getcwd(), f"thresher_redo_endpoint_output_{args.prefix}"))
    if not os.path.exists(args.output):
        print(f"Output directory {args.output} does not exist, creating it.")
        os.makedirs(args.output)
        args.output = os.path.abspath(args.output)
# Read the config files of an existing THRESHER run
def previous_configs(thresher_output):
    """Return the contents of <thresher_output>/config/config_*.yaml"""
    config_dir = os.path.join(thresher_output, "config")
    if not os.path.isdir(config_dir):
        return []
    configs = []
    for config_name in sorted(os.listdir(config_dir)):
        if not (config_name.startswith("config_") and config_name.endswith(".yaml")):
            continue
        with open(os.path.join(config_dir, config_name)) as config_handle:
            configs.append(yaml.safe_load(config_handle) or {})
    return configs
# Read the singleton threshold used by an existing THRESHER run from its config files
def previous_singleton_threshold(thresher_output):
    """Return the singleton_threshold recorded in <thresher_output>/config/config_*.yaml.
    Returns None if no config records it or the configs disagree."""
    thresholds = {config["singleton_threshold"] for config in previous_configs(thresher_output)
                  if isinstance(config.get("singleton_threshold"), int)}
    return thresholds.pop() if len(thresholds) == 1 else None
# Find the earlier THRESHER outputs that an existing run was built on
# A new-full output only has the per-genome files (Bakta, WhatsGNU, assembly_scan, MLST) of the genomes added in that run
# The files of the other genomes stay in the earlier outputs
def previous_outputs(thresher_output):
    """Return thresher_output followed by the earlier outputs it was built on.
    A new-full run records its --thresher_output in <output>/config/config_*.yaml."""
    outputs = [thresher_output]
    # outputs grows during the loop, so the earlier outputs are followed as well
    for output in outputs:
        for config in previous_configs(output):
            earlier_output = config.get("thresher_output")
            if earlier_output and earlier_output not in outputs:
                outputs.append(earlier_output)
    return outputs
# Find a file in the outputs returned by previous_outputs
def previous_file(outputs, *path_parts):
    """Return the path in the first output that has the file, or in outputs[0] if none has it"""
    paths = [os.path.join(output, *path_parts) for output in outputs]
    return next((path for path in paths if os.path.exists(path)), paths[0])
# Validate arguments for new-snps mode
def validate_new_snps(args):
    """Validate the arguments used in new-snps function"""

    # Check new metadata file
    if not os.path.exists(args.new_metadata):
        raise ValidationError(f"New metadata file not found: {args.new_metadata}")

    new_metadata_df = pd.read_csv(args.new_metadata, header=None, sep="\t")

    if new_metadata_df.shape[1] not in [3, 5]:
        raise ValidationError("New metadata file must have 3 or 5 columns to use new-snps mode")
    elif new_metadata_df.shape[1] == 3:
        new_metadata_df[4] = None
        new_metadata_df[5] = None
    new_metadata_df.columns = ["genome_name", "accession", "genome_path", "patient_id", "collection_date"]

    if new_metadata_df["genome_name"].apply(lambda x: str(x).isdigit()).any():
        raise ValidationError("Genome name cannot be pure number. Please provide genome names that are not pure numbers to ensure proper parsing and analysis.")
    
    # Check if there is space in the genome_name column
    # if so, parse the genome_name
    # Parse genome names with invalid characters
    for row_index, name_entry in enumerate(new_metadata_df["genome_name"]):
        sanitized = parse_genome_name(name_entry)
        if sanitized != name_entry:
            print(f"Warning: Genome name '{name_entry}' contains invalid characters, renamed to '{sanitized}'")
            new_metadata_df.at[row_index, "genome_name"] = sanitized
    # Use the absolute path for genome_path
    new_metadata_df["genome_path"] = new_metadata_df["genome_path"].apply(lambda x: os.path.abspath(x))
    if new_metadata_df["accession"].isnull().any():
        raise ValidationError("Accession column contains missing values. If you don't have GenBank accession, please use 'new'(all lower case)")
    
    # Recursively check if genome files exist otherwise snakemake will fail right away
    for genome_path in new_metadata_df["genome_path"]:
        if not os.path.exists(genome_path):
            raise ValidationError(f"Genome file not found: {genome_path}")
        
    # Ensure no duplicate genome names
    if new_metadata_df["genome_name"].duplicated().any():
        raise ValidationError("Duplicate genome names found in the new metadata file. Please ensure all genome names are unique.")
    # Ensure no duplicate genome paths
    if new_metadata_df["genome_path"].duplicated().any():
        raise ValidationError("Duplicate genome paths found in the new metadata file. Please ensure all genome paths are unique.")
    # Print info about number of genomes in the new metadata file
    print(f"New metadata file read successfully. Number of genomes: {new_metadata_df.shape[0]}")

    # Check if transmission clusters can be determined based on if previous THRESHER output contains cluster summary file
    if os.path.exists(os.path.join(args.thresher_output,  "thresher", "output", "clusters_summary.RDS")):
        print("Previous THRESHER output contains cluster summary file.")
        # Check if patient_id is complete
        if new_metadata_df["patient_id"].isnull().any():
            raise ValidationError("Patient ID column contains missing values.")
        else:
            unique_new_patient_count = new_metadata_df['patient_id'].nunique(dropna=True)
            print(f"Number of unique patient IDs in new metadata file: {unique_new_patient_count}")
        # Check if collection_date is complete
        if new_metadata_df["collection_date"].isnull().any():
            raise ValidationError("Collection date column contains missing values.")
    else:
        print("Previous THRESHER output does not contain cluster summary file. Transmission clusters will not be determined.")


    # Check original metadata file (Origninal input file used in full-pipeline mode)
    if not os.path.exists(args.original_metadata):
        raise ValidationError(f"Original metadata file not found: {args.original_metadata}")
    original_metadata_df = pd.read_csv(args.original_metadata, header=None, sep="\t")
    if original_metadata_df.shape[1] not in [3, 5]:
        raise ValidationError("Original metadata file must have 3 or 5 columns")
    if original_metadata_df.shape[1] == 3:
        original_metadata_df[4] = None
        original_metadata_df[5] = None
    original_metadata_df.columns = ["genome_name", "accession", "genome_path", "patient_id", "collection_date"]

    # Check if there is overlap between new and original genomes
    overlapping_genome = set(new_metadata_df["genome_name"]).intersection(set(original_metadata_df["genome_name"]))
    if overlapping_genome:
        raise ValidationError(f"Overlapping genome names found between new and original metadata files: {', '.join(overlapping_genome)}")
    
    # Ensure no duplicate genome names
    if original_metadata_df["genome_name"].duplicated().any():
        raise ValidationError("Duplicate genome names found in the original metadata file. Please ensure all genome names are unique.")
    # Ensure no duplicate genome paths
    if original_metadata_df["genome_path"].duplicated().any():
        raise ValidationError("Duplicate genome paths found in the original metadata file. Please ensure all genome paths are unique.")
    
    # Check the existing THRESHER directory
    if not args.thresher_output or not os.path.exists(args.thresher_output):
        raise ValidationError("Existing THRESHER output directory not found")
    else:
        # Get absolute path
        args.thresher_output =  os.path.abspath(args.thresher_output)
        # Look for output files within the existing THRESHER directory
        thresher_mandatory_output = {
            # Prior strain compositions determined by THRESHER
            "peak_strains": os.path.join(args.thresher_output, "thresher", "output", "peak_strains.RDS"),
            "plateau_strains": os.path.join(args.thresher_output, "thresher", "output", "plateau_strains.RDS"),
            "public_strains": os.path.join(args.thresher_output, "thresher", "output", "public_strains.RDS"),
            "discrepancy_strains": os.path.join(args.thresher_output, "thresher", "output", "discrepancy_strains.RDS"),
            # Prior SNP matrix from the study genomes
            "study_snp_matrix": os.path.join(args.thresher_output, "mummer4_study", "study_snp_matrix.RDS")
        }
        
        thresher_optional_output = {
            # Prior transmission cluster compositions 
            "cluster_summary": os.path.join(args.thresher_output, "thresher", "output", "clusters_summary.csv")
        }
        # Only all files all exist can proceed
        if not all(os.path.exists(f) for f in thresher_mandatory_output.values()):
            missing_files = [f for f in thresher_mandatory_output.values() if not os.path.exists(f)]
            raise ValidationError(f"Missing THRESHER output files: {', '.join(missing_files)}")
        else:
            print(f"Existing THRESHER output directory found: {args.thresher_output}")
        
        if not all(os.path.exists(f) for f in thresher_optional_output.values()):
            print("Warning: Missing prior transmission cluster compositions. " \
            "Clusters will not be analyzed or reported for the new genomes.")
        else:
            print("Prior transmission cluster compositions found.")

    # SNP coverage threshold
    if not args.snp_coverage_threshold:
        print("SNP coverage threshold not provided, using default threshold of 80")
        args.snp_coverage_threshold = 80
    elif args.snp_coverage_threshold < 0 or args.snp_coverage_threshold > 100:
        print("SNP coverage threshold must be between 0 and 100, using default threshold of 80")
        args.snp_coverage_threshold = 80
    
    # Check species
    if not args.species:
        raise ValidationError("Species must be provided")
    elif args.species not in {"sau", "sepi", "cdiff", "kp", "ecoli"}:
        raise ValidationError(f"Species must be one of: sau, sepi, cdiff, kp, ecoli")
    
    # Check threads, if not provided, use 1 thread
    if not args.threads:
        print("Thread number not provided or invalid, using 1 thread")
        args.threads = 1
    elif args.threads < 1:
        print("Thread number must be a positive integer, using 1 thread")
        args.threads = 1
    elif args.threads > os.cpu_count():
        print(f"Thread number exceeds available threads ({os.cpu_count()}), using 1 thread")
        args.threads = 1
        
    # Check prefix
    if not args.prefix:
        print("Prefix not provided, using default prefix: current timestamp in the format of YYYY_MM_DD_HHMMSS")
        args.prefix = time.strftime("%Y_%m_%d_%H%M%S")
    
    # Check output directory
    if not args.output:
        print(f"Output directory not provided, creating a directory named 'thresher_new_snps_{args.prefix} under current working directory({os.getcwd()}) as output directory")
        args.output = os.path.abspath(os.path.join(os.getcwd(), f"thresher_new_snps_{args.prefix}"))
    if not os.path.exists(args.output):
        print(f"Output directory {args.output} does not exist, creating it.")
        os.makedirs(args.output)
        args.output = os.path.abspath(args.output)

    # Check conda prefix
    if not args.conda_prefix:
        print("Conda environment path not provided, using default path: <OUTPUT>/conda_envs_<YYYY_MM_DD_HHMMSS>")
        args.conda_prefix = os.path.abspath(f"{args.output}/conda_envs_{args.prefix}")
# Validate arguments for new-full mode
def validate_new_full(args):
    """Validate the arguments used in new-full function"""
    
    # Check new metadata file
    if not os.path.exists(args.new_metadata):
        raise ValidationError(f"New metadata file not found: {args.new_metadata}")

    new_metadata_df = pd.read_csv(args.new_metadata, header=None, sep="\t")

    if new_metadata_df.shape[1] not in [3, 5]:
        raise ValidationError("New metadata file must have 3 or 5 columns to use new-full mode")
    elif new_metadata_df.shape[1] == 3:
        new_metadata_df[4] = None
        new_metadata_df[5] = None
    new_metadata_df.columns = ["genome_name", "accession", "genome_path", "patient_id", "collection_date"]

    if new_metadata_df["genome_name"].apply(lambda x: str(x).isdigit()).any():
        raise ValidationError("Genome name cannot be pure number. Please provide genome names that are not pure numbers to ensure proper parsing and analysis.")
    
    # Check if there is space in the genome_name column
    # if so, parse the genome_name
    # Parse genome names with invalid characters
    for row_index, name_entry in enumerate(new_metadata_df["genome_name"]):
        sanitized = parse_genome_name(name_entry)
        if sanitized != name_entry:
            print(f"Warning: Genome name '{name_entry}' contains invalid characters, renamed to '{sanitized}'")
            new_metadata_df.at[row_index, "genome_name"] = sanitized
    # Use the absolute path for genome_path
    new_metadata_df["genome_path"] = new_metadata_df["genome_path"].apply(lambda x: os.path.abspath(x))
    if new_metadata_df["accession"].isnull().any():
        raise ValidationError("Accession column contains missing values. If you don't have GenBank accession, please use 'new'(all lower case)")
    
    # Recursively check if genome files exist otherwise snakemake will fail right away
    for genome_path in new_metadata_df["genome_path"]:
        if not os.path.exists(genome_path):
            raise ValidationError(f"Genome file not found: {genome_path}")
    # Print info about number of genomes in the new metadata file
    print(f"New metadata file read successfully. Number of genomes: {new_metadata_df.shape[0]}")
    
    # Ensure no duplicate genome names
    if new_metadata_df["genome_name"].duplicated().any():
        raise ValidationError("Duplicate genome names found in the new metadata file. Please ensure all genome names are unique.")
    # Ensure no duplicate genome paths
    if new_metadata_df["genome_path"].duplicated().any():
        raise ValidationError("Duplicate genome paths found in the new metadata file. Please ensure all genome paths are unique.")
    # Check if transmission clusters can be determined based on if previous THRESHER output contains cluster summary file
    if os.path.exists(os.path.join(args.thresher_output,  "thresher", "output", "clusters_summary.RDS")):
        print("Previous THRESHER output contains cluster summary file.")
        # Check if patient_id is complete
        if new_metadata_df["patient_id"].isnull().any():
            raise ValidationError("Patient ID column contains missing values.")
        else:
            unique_new_patient_count = new_metadata_df['patient_id'].nunique(dropna=True)
            print(f"Number of unique patient IDs in new metadata file: {unique_new_patient_count}")
        # Check if collection_date is complete
        if new_metadata_df["collection_date"].isnull().any():
            raise ValidationError("Collection date column contains missing values.")
    else:
        print("Previous THRESHER output does not contain cluster summary file. Transmission clusters will not be determined.")

    # Check original metadata file (Origninal input file used in full-pipeline mode)
    if not os.path.exists(args.original_metadata):
        raise ValidationError(f"Original metadata file not found: {args.original_metadata}")
    original_metadata_df = pd.read_csv(args.original_metadata, header=None, sep="\t")
    if original_metadata_df.shape[1] not in [3, 5]:
        raise ValidationError("Original metadata file must have 3 or 5 columns")
    if original_metadata_df.shape[1] == 3:
        original_metadata_df[4] = None
        original_metadata_df[5] = None
    original_metadata_df.columns = ["genome_name", "accession", "genome_path", "patient_id", "collection_date"]
    
    if original_metadata_df["genome_name"].apply(lambda x: str(x).isdigit()).any():
        raise ValidationError("Genome name cannot be pure number. Please provide genome names that are not pure numbers to ensure proper parsing and analysis.")
    #  Check if there is space in the genome_name column
    # if so, parse the genome_name
    # Parse genome names with invalid characters
    for row_index, name_entry in enumerate(original_metadata_df["genome_name"]):
        sanitized = parse_genome_name(name_entry)
        if sanitized != name_entry:
            print(f"Warning: Genome name '{name_entry}' contains invalid characters, renamed to '{sanitized}'")
            original_metadata_df.at[row_index, "genome_name"] = sanitized
    # Create another dataframe to keep those genomes without accession number, which are those not publicly available in GenBank
    filtered_original_metadata_df = original_metadata_df[original_metadata_df["accession"] == "new"]
    
    # Check if there is overlap between new and original genomes
    overlapping_genome = set(new_metadata_df["genome_name"]).intersection(set(original_metadata_df["genome_name"]))
    if overlapping_genome:
        raise ValidationError(f"Overlapping genome names found between new and original metadata files: {', '.join(overlapping_genome)}")
    
    # Check the existing THRESHER directory
    if not args.thresher_output or not os.path.exists(args.thresher_output):
        raise ValidationError("Existing THRESHER output directory not found")
    else:
        # Get absolute path
        args.thresher_output =  os.path.abspath(args.thresher_output)
        # If the existing run is a new-full run, also look for per-genome files in the earlier outputs it was built on
        previous_output_dirs = previous_outputs(args.thresher_output)
        # Look for output files within the existing THRESHER directory
        thresher_mandatory_output = {
            # Prior whatsGNU top genome output
            "whatsgnu_results": {genome: previous_file(previous_output_dirs, "whatsgnu", "whatsgnu_results", f"{genome}_WhatsGNU_topgenomes.txt") for genome in filtered_original_metadata_df["genome_name"]},
            # Prior strain compositions determined by THRESHER
            "peak_strains": os.path.join(args.thresher_output, "thresher", "output", "peak_strains.RDS"),
            "plateau_strains": os.path.join(args.thresher_output, "thresher", "output", "plateau_strains.RDS"),
            "public_strains": os.path.join(args.thresher_output, "thresher", "output", "public_strains.RDS"),
            "discrepancy_strains": os.path.join(args.thresher_output, "thresher", "output", "discrepancy_strains.RDS"),
            # Prior SNP matrix from the study genomes
            "study_snp_matrix": os.path.join(args.thresher_output, "mummer4_study", "study_snp_matrix.RDS"),
            # Prior SNP matrix from the public genomes
            "public_snp_matrix": os.path.join(args.thresher_output, "mummer4_public", "public_snp_matrix.RDS"),
            # Prior panaroo result directory.
            # Verify panaroo output by checking for core_gene_alignment_filtered.aln;
            # if this file exists, other panaroo outputs are expected to be present.
            "panaroo_results": os.path.join(args.thresher_output, "panaroo","core_gene_alignment_filtered.aln"),
            # Prior bakta annotation results
            "bakta_annotations": {genome: previous_file(previous_output_dirs, "bakta_annotation", genome, f"{genome}.gff3") for genome in original_metadata_df["genome_name"]}
        }
        
        thresher_optional_output = {
            # Prior transmission cluster compositions 
            "cluster_summary": os.path.join(args.thresher_output, "thresher", "output", "clusters_summary.csv")
        }
        # Only all files exist can proceed
        # Because whatsGNU_results and bakta_annotations are dictionaries, we need to flatten them first
        
        thresher_optional_output_flat = [file for value_entry in thresher_optional_output.values() for file in (value_entry.values() if isinstance(value_entry, dict) else [value_entry])]
        thresher_mandatory_output_flat = [file for value_entry in thresher_mandatory_output.values() for file in (value_entry.values() if isinstance(value_entry, dict) else [value_entry])]

        if not all(os.path.exists(file) for file in thresher_mandatory_output_flat):
            missing_files = [file for file in thresher_mandatory_output_flat if not os.path.exists(file)]
            raise ValidationError(f"Missing THRESHER output files: {', '.join(missing_files)}\n"
                                  f"Searched in: {', '.join(previous_output_dirs)}")
        else:
            print(f"Existing THRESHER output directory found: {args.thresher_output}")

        # A genome of the existing run that is not in the original metadata would not be compared with the new genomes
        previous_groups = os.path.join(args.thresher_output, "thresher", "input", "hierarchical_clustering_groups_simplified.csv")
        if os.path.exists(previous_groups):
            previous_genomes = pd.read_csv(previous_groups, dtype=str, keep_default_na=False)["genome"]
            missing_genomes = sorted(set(previous_genomes) - set(original_metadata_df["genome_name"]))
            if missing_genomes:
                raise ValidationError(f"Genomes of the existing THRESHER run not found in the original metadata file: {', '.join(missing_genomes)}")

        if not all(os.path.exists(file) for file in thresher_optional_output_flat):
            print("Warning: Missing prior transmission cluster compositions. " \
            "Clusters will not be analyzed or reported for the new genomes.")
        else:
            print("Prior transmission cluster compositions found.")
    # Check prefix
    if not args.prefix:
        args.prefix = time.strftime("%Y_%m_%d_%H%M%S")
        print(f"Prefix not provided, using default prefix: current timestamp in the format of YYYY_MM_DD_HHMMSS, which is {args.prefix}")
    
    # Check output directory
    if not args.output:
        print(f"Output directory not provided, creating a directory named 'thresher_new_full_{args.prefix}' under current working directory({os.getcwd()}) as output directory")
        args.output = os.path.abspath(os.path.join(os.getcwd(), f"thresher_new_full_{args.prefix}"))

    if not os.path.exists(args.output):
        print(f"Output directory {args.output} does not exist, creating it.")
        os.makedirs(args.output)
        args.output = os.path.abspath(args.output)

    # Check conda prefix
    if not args.conda_prefix:
        print(f"Conda environment path not provided, using default path: {args.output}/conda_envs_{args.prefix}")
        args.conda_prefix = os.path.abspath(f"{args.output}/conda_envs_{args.prefix}")

        
    # Check species
    if not args.species:
        raise ValidationError("Species must be provided")
    elif args.species not in {"sau", "sepi", "cdiff", "kp", "ecoli"}:
        raise ValidationError(f"Species must be one of: sau, sepi, cdiff, kp, ecoli")
    
    # Check whatsgnu_db_path
    if not args.whatsgnu_db_path:
        print(f"WhatsGNU database path not provided. WhatsGNU database will be downloaded to {args.output}/whatsgnu/db")
    else:
        # Check if the file exists in the provided whatsgnu_db_path)
        if not os.path.exists(args.whatsgnu_db_path):
            print(f"WhatsGNU database file not found in the provided whatsgnu_db_path: {args.whatsgnu_db_path}")
            print(f"WhatsGNU database will be downloaded to {args.output}/whatsgnu/db")
            args.whatsgnu_db_path = "None"
        else:
            print(f"WhatsGNU database file found at: {args.whatsgnu_db_path}")

    # Check bakta_db_path, bakta_db_type and the AMRFinderPlus database inside a provided Bakta database
    validate_bakta_db(args)
    
    # Check the existing THRESHER directory
    if not args.thresher_output or not os.path.exists(args.thresher_output):
        raise ValidationError("Existing THRESHER output directory not found")
    else:
        # Get absolute path
        args.thresher_output =  os.path.abspath(args.thresher_output)
        # Look for peak_strains.RDS, plateau_strains.RDS, public_strains.RDS, and discrepancy_strains.RDS within the existing THRESHER directory
        thresher_output = {
            "peak": os.path.join(args.thresher_output, "thresher", "output", "peak_strains.RDS"),
            "plateau": os.path.join(args.thresher_output, "thresher", "output", "plateau_strains.RDS"),
            "public": os.path.join(args.thresher_output, "thresher", "output", "public_strains.RDS"),
            "discrepancy": os.path.join(args.thresher_output, "thresher", "output", "discrepancy_strains.RDS"),
        }
        # Only 4 files all exist can proceed
        if not all(os.path.exists(f) for f in thresher_output.values()):
            missing_files = [f for f in thresher_output.values() if not os.path.exists(f)]
            raise ValidationError(f"Missing THRESHER output files: {', '.join(missing_files)}")
        else:
            print(f"Existing THRESHER output directory found: {args.thresher_output}")
    
    # Check threads, if not provided, use 1 thread
    if not args.threads:
        print("Thread number not provided or invalid, using 1 thread")
        args.threads = 1
    elif args.threads < 1:
        print("Thread number must be a positive integer, using 1 thread")
        args.threads = 1
    elif args.threads > os.cpu_count():
        print(f"Thread number exceeds available threads ({os.cpu_count()}), using 1 thread")
        args.threads = 1

    # SNP coverage threshold
    if not args.snp_coverage_threshold:
        print("SNP coverage threshold not provided, using default threshold of 80")
        args.snp_coverage_threshold = 80
    elif args.snp_coverage_threshold < 0 or args.snp_coverage_threshold > 100:
        print("SNP coverage threshold must be between 0 and 100, using default threshold of 80")
        args.snp_coverage_threshold = 80

    # Check core gene threshold
    if not args.core_threshold:
        print("Core gene threshold not provided, using default threshold of 0.95")
        args.core_threshold = 0.95
    elif args.core_threshold <= 0.0 or args.core_threshold > 1.0:
        print("Core gene threshold must be between 0.0 and 1.0, using default threshold of 0.95")
        args.core_threshold = 0.95
    
    # Check core bootstrap method
    if not args.core_bootstrap_method or args.core_bootstrap_method not in {"ultrafast", "nonparametric"}:
        print("Unsupported core bootstrap method, using default method 'ultrafast'")
        args.core_bootstrap_method = "ultrafast"

    # Check core bootstrap number
    if not args.core_bootstrap_number:
        if args.core_bootstrap_method == "ultrafast":
            print("Core bootstrap number not provided, using default 1000 replicates for ultrafast method")
            args.core_bootstrap_number = 1000
        elif args.core_bootstrap_method == "nonparametric":
            print("Core bootstrap number not provided, using default 100 replicates for standard nonparametric method")
            args.core_bootstrap_number = 100
    
    # Check group bootstrap method
    if not args.group_bootstrap_method or args.group_bootstrap_method not in {"ultrafast", "nonparametric"}:
        print("Unsupported group bootstrap method, using default method 'ultrafast'")
        args.group_bootstrap_method = "ultrafast"
    
    # Check group bootstrap number
    if not args.group_bootstrap_number:
        if args.group_bootstrap_method == "ultrafast":
            print("Group bootstrap number not provided, using default 1000 replicates for ultrafast method")
            args.group_bootstrap_number = 1000
        elif args.group_bootstrap_method == "nonparametric":
            print("Group bootstrap number not provided, using default 100 replicates for standard nonparametric method")
            args.group_bootstrap_number = 100
    
    # Check the value of threshold_ceiling
    if type(args.threshold_ceiling) is not int:
        print("Threshold ceiling(--threshold_ceiling) must be a positive integer, using default 500")
        args.threshold_ceiling = 500
    if not args.threshold_ceiling:
        print("Threshold ceiling(--threshold_ceiling) not provided, using default 500")
        args.threshold_ceiling = 500
    elif args.threshold_ceiling < 0:
        print("Threshold ceiling(--threshold_ceiling) must be a positive integer, using default 500")
        args.threshold_ceiling = 500
    
    # Check the value of threshold_floor
    if type(args.threshold_floor) is not int:
        print("Threshold floor(--threshold_floor) must be a positive integer, using default 5")
        args.threshold_floor = 5
    if not args.threshold_floor:
        print("Threshold floor(--threshold_floor) not provided, using default 5")
        args.threshold_floor = 5
    elif args.threshold_floor < 0:
        print("Threshold floor(--threshold_floor) must be a positive integer, using default 5")
        args.threshold_floor = 5
    # Check the relationship between threshold_floor and threshold_ceiling
    if args.threshold_floor >= args.threshold_ceiling:
        print("Threshold floor must be smaller than threshold ceiling. Using default threshold floor of 5 and threshold ceiling of 500")
        args.threshold_floor = 5
        args.threshold_ceiling = 500
    
    # Check the value of singleton_threshold
    if type(args.singleton_threshold) is not int:
        print("Singleton SNP distance threshold(--singleton_threshold) must be a positive integer, using default 100")
        args.singleton_threshold = 100
    if not args.singleton_threshold:
        print("Singleton SNP distance threshold(--singleton_threshold) not provided, using default 100")
        args.singleton_threshold = 100
    elif args.singleton_threshold < 0:
        print("Singleton SNP distance threshold(--singleton_threshold) must be a positive integer, using default 100")
        args.singleton_threshold = 100
    
    if type(args.correction_bootstrap) is not int:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) must be an integer between 0 and 100, using default 0")
        args.correction_bootstrap = 0
    if not args.correction_bootstrap:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) not provided, using default 0")
        args.correction_bootstrap = 0
    elif args.correction_bootstrap < 0 or args.correction_bootstrap > 100:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) must be between 0 and 100, using default 0")
        args.correction_bootstrap = 0
    
    # Check the bool of use_cladebreaker
    if not args.use_cladebreaker:
        print("use_cladebreaker not provided, using default 'True'")
        args.use_cladebreaker = True
    elif args.use_cladebreaker not in {True, False}:
        print("Unsupported option for use_cladebreaker, using default 'True'")
        args.use_cladebreaker = True

    # check endpoint method
    # available options: {plateau, peak, discrepancy, public}
    if args.endpoint not in {"plateau", "peak", "discrepancy", "public"}:
        print("Unsupported endpoint method, using default method 'plateau'")
        args.endpoint = "plateau"

    if args.endpoint == "plateau" and not args.plateau_length:
        print("Plateau length not provided, using default length of 15")
        args.plateau_length = 15
# Validate arguments for cladebreaker_off mode
def validate_cladebreaker_off(args):
    """Validate the arguments used in cladebreaker_off function"""
    # Check prefix
    if not args.prefix:
        print("Prefix not provided, using default prefix: current timestamp in the format of YYYY_MM_DD_HHMMSS")
        args.prefix = time.strftime("%Y_%m_%d_%H%M%S")
    
    # Check the value of threshold_ceiling
    if type(args.threshold_ceiling) is not int:
        print("Threshold ceiling(--threshold_ceiling) must be a positive integer, using default 500")
        args.threshold_ceiling = 500
    if not args.threshold_ceiling:
        print("Threshold ceiling(--threshold_ceiling) not provided, using default 500")
        args.threshold_ceiling = 500
    elif args.threshold_ceiling < 0:
        print("Threshold ceiling(--threshold_ceiling) must be a positive integer, using default 500")
        args.threshold_ceiling = 500
    
    # Check the value of threshold_floor
    if type(args.threshold_floor) is not int:
        print("Threshold floor(--threshold_floor) must be a positive integer, using default 5")
        args.threshold_floor = 5
    if not args.threshold_floor:
        print("Threshold floor(--threshold_floor) not provided, using default 5")
        args.threshold_floor = 5
    elif args.threshold_floor < 0:
        print("Threshold floor(--threshold_floor) must be a positive integer, using default 5")
        args.threshold_floor = 5
    # Check the relationship between threshold_floor and threshold_ceiling
    if args.threshold_floor >= args.threshold_ceiling:
        print("Threshold floor must be smaller than threshold ceiling. Using default threshold floor of 5 and threshold ceiling of 500")
        args.threshold_floor = 5
        args.threshold_ceiling = 500
    
    # Check the value of singleton_threshold
    if type(args.singleton_threshold) is not int:
        print("Singleton SNP distance threshold(--singleton_threshold) must be a positive integer, using default 100")
        args.singleton_threshold = 100
    if not args.singleton_threshold:
        print("Singleton SNP distance threshold(--singleton_threshold) not provided, using default 100")
        args.singleton_threshold = 100
    elif args.singleton_threshold < 0:
        print("Singleton SNP distance threshold(--singleton_threshold) must be a positive integer, using default 100")
        args.singleton_threshold = 100

    # Check plateau length
    if not args.plateau_length:
        print("Plateau length not provided, using default length of 15")
        args.plateau_length = 15
    
    # Check if plateau length is a positive integer
    elif type(args.plateau_length) is not int or args.plateau_length < 1:
        print("Plateau length must be a positive integer, using default length of 15")
        args.plateau_length = 15
    
    # Check the value of correction_bootstrap
    if type(args.correction_bootstrap) is not int:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) must be an integer between 0 and 100, using default 0")
        args.correction_bootstrap = 0
    if not args.correction_bootstrap:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) not provided, using default 0")
        args.correction_bootstrap = 0
    elif args.correction_bootstrap < 0 or args.correction_bootstrap > 100:
        print("Minimum bootstrap support threshold for applying phylogenetic corrections(--correction_bootstrap) must be between 0 and 100, using default 0")
        args.correction_bootstrap = 0

    # Check the existing THRESHER directory
    if not args.thresher_output or not os.path.exists(args.thresher_output):
        raise ValidationError("Existing THRESHER output directory not found")
    else:
        # Get absolute path
        args.thresher_output =  os.path.abspath(args.thresher_output)
        # Look for peak_strains.RDS, plateau_strains.RDS, public_strains.RDS, and discrepancy_strains.RDS within the existing THRESHER directory
        thresher_output = {
            "hierarchical_groups": os.path.join(args.thresher_output, "thresher", "input", "hierarchical_clustering_groups.RDS"),
            "thresher_input": os.path.join(args.thresher_output, "thresher", "input", "thresher_input.RDS"),
            "study_snp_matrix": os.path.join(args.thresher_output, "mummer4_study", "study_snp_matrix.RDS"),
            "public_snp_matrix": os.path.join(args.thresher_output, "mummer4_public", "public_snp_matrix.RDS"),
            "group_tree": os.path.join(args.thresher_output, "iqtree","group_tree","iqtree_group.txt")
        }
        # Only when all files exist can the mode proceed
        if not all(os.path.exists(f) for f in thresher_output.values()):
            missing_files = [f for f in thresher_output.values() if not os.path.exists(f)]
            raise ValidationError(f"Missing THRESHER output files: {', '.join(missing_files)}")
        else:
            print(f"Existing THRESHER output directory found: {args.thresher_output}")
    
    # Check new output directory
    if not args.output:
        print(f"Output directory not provided, creating a directory named 'thresher_cladebreaker_off_{args.prefix} under current working directory({os.getcwd()}) as output directory")
        args.output = os.path.abspath(os.path.join(os.getcwd(), f"thresher_cladebreaker_off_{args.prefix}"))
    if not os.path.exists(args.output):
        print(f"Output directory {args.output} does not exist, creating it.")
        os.makedirs(args.output)
        args.output = os.path.abspath(args.output)
    
    # Check conda prefix
    if not args.conda_prefix:
        print("Conda environment path not provided, using default path: <OUTPUT>/conda_envs_<YYYY_MM_DD_HHMMSS>")
        args.conda_prefix = os.path.abspath(f"{args.output}/conda_envs_{args.prefix}")
    