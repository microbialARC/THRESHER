import os
import pandas as pd
import glob

# Import from snakemake
# Compared to the full-pipeline snippy_input.py, this script handles both new genomes and original genomes
# Merge new and original variable and then proceed with the same logic as snippy_input.py

# HC group is updated to include both new and original genomes
hc_group_path = snakemake.input.hc_groups_csv
# Merge new and original study genome paths
new_genome_path = snakemake.params.new_genome_path
original_genome_path = snakemake.params.original_genome_path
genome_path = original_genome_path | new_genome_path
# Merge new and original study accessions
new_study_accession = snakemake.params.new_study_accession
new_study_accession.discard("new")
original_study_accession = snakemake.params.original_study_accession
original_study_accession.discard("new")
study_accession = new_study_accession | original_study_accession
# the public genome path is the path to the directory containing all public genomes used in the analysis
# The new output only has the public genomes of the new genomes
# The public genomes of the original genomes are in the previous output and the earlier outputs it was built on
new_public_genome_path = snakemake.params.new_public_genome_path
original_public_genome_path = snakemake.params.original_public_genome_path
public_genome_path = [new_public_genome_path] + original_public_genome_path
# Merge new and original actual downloaded top genomes
new_actual_download_topgenomes_path = snakemake.input.actual_download_topgenomes
original_actual_download_topgenomes_path = [f"{path_entry}/actual_download_topgenomes.txt" for path_entry in original_public_genome_path]
actual_download_topgenomes = set()
for path_entry in [new_actual_download_topgenomes_path] + original_actual_download_topgenomes_path:
    with open(path_entry, 'r') as f:
        actual_download_topgenomes.update(line.strip() for line in f if line.strip())
# Merge new and original whatsgnu results
new_whatsgnu_path = snakemake.input.new_whatsgnu_results
original_whatsgnu_path = snakemake.params.original_whatsgnu_results
whatsgnu_path = new_whatsgnu_path + original_whatsgnu_path
# Merge new and original assembly scan results
new_assembly_scan_path = snakemake.input.new_assembly_scan_results
original_assembly_scan_path = snakemake.params.original_assembly_scan_results
assembly_scan_path = new_assembly_scan_path + original_assembly_scan_path
# tab_dir is the directory to store the tab files for new hierachical groups using snippy-multi
tab_dir = snakemake.params.tab_dir
script_dir = snakemake.params.script_dir
threads = snakemake.threads
# Use the maximum memory in the local system for snippy-multi in GB
memory = os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') // (1024 ** 3)

os.makedirs(tab_dir, exist_ok=True)
os.makedirs(script_dir, exist_ok=True)
# Create dict of both whatsgnu_path and assembly_scan_path
whatsgnu_path_dict = {os.path.basename(path_entry).replace('_WhatsGNU_topgenomes.txt', ''): path_entry for path_entry in whatsgnu_path}
assembly_scan_path_dict = {os.path.basename(path_entry).replace('_assembly_scan.txt', ''): path_entry for path_entry in assembly_scan_path}

# Snippy groups with no less than 4 genomes
# IQtree: It makes no sense to perform bootstrap with less than 4 sequences
# The sequences include both study genomes and public genomes

hc_group = pd.read_csv(hc_group_path)
snippy_groups = sorted(hc_group['group'].value_counts().index.tolist())

# This iteration will find the genome with largest N50 as reference 
# Create the tab files for each group
# Used for creating the snippy-multi command
# Only groups with total genome count (study + public) >=4 or more than 1 study genome will have tab files created and be included in reference_dict
reference_dict = {}

for group in snippy_groups:
    # Exclude the overlimit genomes from snippy and later IQtree
    group_genomes = hc_group[(hc_group['group'] == group) & (hc_group['overlimit'] != True)]['genome'].tolist()
    if len(group_genomes) <= 1:
        continue
    else:
        group_n50_dict = {}
        group_public_genomes = set()
        for genome in group_genomes:
            # N50 for each group genome
            assembly_scan = pd.read_csv(assembly_scan_path_dict[genome], sep='\t', header=None)
            group_n50_dict[genome] = int(assembly_scan[assembly_scan[1] == 'n50_contig_length'].iloc[0, 2])
            # Introduce top3 public genomes from whatsgnu results for each group genome
            whatsgnu = pd.read_csv(whatsgnu_path_dict[genome], sep='\t', skiprows=1, header=None)
            # Only keep the public genomes with GCA
            whatsgnu = whatsgnu[whatsgnu[0].str.contains('GCA_')]
            whatsgnu_genomes = set(whatsgnu[0].unique())
            # Because for some whatsgnu database, the genome name may contain different naming styles
            # First split by "_", then find the position of "GCA".
            # Only take the "GCA" and the next part (9-digit accession)
            # Normalize genome names: extract the GCA accession and its following part if present
            extracted = set()

            for genome_entry in whatsgnu_genomes:
                genome_name_parts = genome_entry.split("_")
                # find first part starting with GCA
                gca_index = [i for i, part in enumerate(genome_name_parts) if part.startswith("GCA")]
                gca_index_value = gca_index[0]
                extracted.add("_".join(genome_name_parts[gca_index_value:gca_index_value+2]))
            
            # Also ensure they are in the actual downloaded top genomes
            extracted = {genome for genome in extracted if genome in actual_download_topgenomes}
            # And then from the extracted filtered by actual downloaded top genomes
            # Take the first 3 as top_genomes if the count is more than 3
            # If less than 3, take all
            # if none, take none
            top_genomes = list(extracted)[:3]
            group_public_genomes.update(top_genomes)
            if study_accession: 
                group_public_genomes = group_public_genomes - study_accession
        # If the count of public genomes and study genomes together is less than 4, skip
        # Or if there is only 1 study genome in the group, skip
        group_total_genomes_count = len(group_genomes) + len(group_public_genomes)
        if group_total_genomes_count < 4:
            continue
        else:
            reference = max(group_n50_dict, key=group_n50_dict.get)
            reference_dict[group] = reference
            # Create the tab file
            with open(f'{tab_dir}/Group{group}.tab', 'w') as f:
                for genome in group_genomes:
                    if genome != reference:
                        f.write(f"{genome}\t{genome_path[genome]}\n")
                for public_genome in group_public_genomes:
                    # Search the public genomes in both new and original public genome paths
                    # new first, then original
                    # If not found in any of them, raise error
                    putative_paths = [f"{path_entry}/{public_genome}.fna" for path_entry in public_genome_path]
                    existing_paths = [path_entry for path_entry in putative_paths if os.path.exists(path_entry)]
                    if not existing_paths:
                        raise FileNotFoundError(f"Public genome {public_genome} not found in any of: {', '.join(public_genome_path)}")
                    f.write(f"{public_genome}\t{existing_paths[0]}\n")
                
# Create the reference.txt file summarizing the reference genome for each group in analysis_groups
with open(f'{tab_dir}/snippy_reference.txt', 'w') as f:
        f.write(f"Group\tReference\n")
        for group, reference in reference_dict.items():
            f.write(f"Group{group}\t{reference}\n")
# Create the snippy-multi command
with open(f'{script_dir}/snippy_multi.sh', 'w') as f:
    for group in reference_dict.keys():
        f.write(f"snippy-multi {tab_dir}/Group{group}.tab --ref {genome_path[reference_dict[group]]} --cpus {threads} --ram {memory} > Group{group}.sh\n")