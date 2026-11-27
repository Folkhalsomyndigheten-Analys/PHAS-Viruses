/* IRMA: Iterative Refinement Meta-Assembler

homepage: https://wonder.cdc.gov/amd/flu/irma/

IRMA was designed for the robust assembly, variant calling, and phasing of highly variable RNA viruses. 
Currently IRMA is deployed with modules for influenza, ebolavirus and coronavirus

input:
    tuple: sample name, path to reads,// can be 1 fastq or 2
    val: profile: What IRMA modules to run (e.g. FLU-minion profile for nanopore, FLU for ion torrent or Illumina)
    str: extra parameters
output:
    tuple: reference name, reference fasta
    tuple: sample name, file for json, version file
    tuple: sample name, bam file
    tuple: sample name, report tables, amended consensus fasta
    tuple: sample name, vcf files
*/

process irma {
      container "docker.io/cdcgov/irma:v1.2.1"
    input:
        tuple val(prefix), path(reads), path(settings)
        val(profile)
        
        val(extra_params)
    output:
        tuple val(prefix), path("IRMA_reference.fasta"), emit: reference
        tuple val(prefix), path("${prefix}_irma.json"),path("version.txt"), emit: for_json
        tuple val(prefix), path("${prefix}/*.bam"), emit: bam
        tuple val(prefix), path("${prefix}/tables/*.txt"), path("amended_consensus.fasta"),path("version.txt"), emit: tables
        tuple val(prefix), path("${prefix}/*.fasta"), emit: fasta
        tuple val(prefix), path("${prefix}/*.vcf"),path("version.txt"), emit: vcf
        tuple val(prefix), path("${prefix}/"), emit: folder
        tuple val(prefix), path("version.txt"), emit: version
        tuple val(prefix), path("padded_consensus.fasta"), emit: padded_consensus

    script:
        """
	IRMA ${profile} ${reads} ${prefix} -c ${settings}

        cat ${prefix}/*.fasta > IRMA_reference.fasta
        
        cat ${prefix}/amended_consensus/*.fa > amended_consensus.fasta

        if ls ${prefix}/amended_consensus/*.pad.fa 1>/dev/null 2>&1; then
            cat ${prefix}/amended_consensus/*.pad.fa > padded_consensus.fasta
        else
            touch padded_consensus.fasta
        fi

        IRMA --version | head -n 1 > version.txt
        touch ${prefix}_irma.json
        """
}



/* process_irma2json

Python script to look for the files in the folder and merge them into a single json file

input:
    tuple: sample name, report tables, amended consensus fasta 

output:
    tuple: sample name, json file

*/
process process_irma_tables2json {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(tables),  path(fasta), path(version)
    output:
        tuple val(prefix), path("${prefix}_irma.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        #!/usr/bin/env python
import os
import pandas as pd
import json

fasta_file = "${fasta}"

#Set up a loop to get the data from the files
#Standard output from IRMA:
to_get = ["allAlleles", "coverage", "deletions", "insertions", "variants", "READ_COUNTS"]

# List all .txt files in the folder
current_folder = os.getcwd()

# List all .txt files in the current folder
files_x = [f for f in os.listdir(current_folder) if f.endswith('.txt')]

# Dictionary to store merged data as a subsequential dict
merged_data = {}

# Loop through the patterns in to_get
for pattern in to_get:
    temp = []
    # Filter files matching the current pattern
    for file in files_x:
        if pattern in file:
            # Read the file into a pandas DataFrame
            file_path = os.path.join(current_folder, file)
            input_df = pd.read_csv(file, sep="\t", header=0)
            temp.append(input_df)

    # Merge all DataFrames for the current pattern
    if temp:
        output_df = pd.concat(temp, ignore_index=True)
        merged_data[pattern] = output_df.to_dict(orient="records")

def read_fasta_to_dataframe(fasta_file):
    fasta_dict = {}
    with open(fasta_file, 'r') as file:
        header = None
        sequence = []
        for line in file:
            line = line.strip()
            if line.startswith(">"):
                if header:
                    fasta_dict[header] = ''.join(sequence)
                header = line  # Remove the ">" character
                sequence = []
            else:
                sequence.append(line)
        if header:
            fasta_dict[header] = ''.join(sequence)

    # Convert the dictionary to a pandas DataFrame
    df = pd.DataFrame(list(fasta_dict.items()), columns=['Header', 'Sequence'])
    return df

fasta_df = read_fasta_to_dataframe(fasta_file)
merged_data["amended_consensus"] =  fasta_df.to_dict(orient="records")


try:
    with open("${version}", 'r') as infile:
        version_list = infile.readlines()
        print(version_list)

    version_list = [x.strip() for x in version_list]
except Exception as es:
    print(str(es))
    version_list = [""]

# Each sub-table becomes its own top-level key (irma_allAlleles, irma_coverage, etc.)
# so the data lake receives flat list-of-records under each key
core = {}
for pattern, records in merged_data.items():
    core[f"irma_{pattern}"] = {"data": records, "version": version_list}

output_path = os.path.join(f"${prefix}_irma.json")
print(f"output_path: {output_path}")
with open(output_path, "w") as f:
    json.dump(core, f, indent=4)
"""
}

/* process_vcf_merge2json

Python script to look for the vcf in the folder, read them as a table and merge them into a single json file


input:
    tuple: sample name, vcf files

output:
    tuple: sample name, json file

*/
process process_irma_vcf2json {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(vcf), path(version)
    output:
        tuple val(prefix), path("${prefix}_irma_vcf.json"), emit: json
    script:
          """
        #!/usr/bin/env python
        import os
        import pandas as pd
        import json

        print(f"VCF: ${vcf}")
        merged_data = {}
        # List all .vcf files in the folder
        current_folder = os.getcwd()
        files_x = [f for f in os.listdir(current_folder) if f.endswith('.vcf')]
        print(files_x)

        def merge_vcf_files(input_folder):
            # List all VCF files in the input folder
            vcf_files = [os.path.join(input_folder, f) for f in os.listdir(input_folder) if f.endswith('.vcf')]
            if not vcf_files:
                return

            # start with an empty df to store the merged data
            merged_df = pd.DataFrame()
            column_names = ['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO']
            for vcf_file in vcf_files:
                try:

                    # Read the VCF file into a df
                    vcf_df = pd.read_csv(vcf_file, comment='#', sep='\t', header=None, names=column_names)
                    if vcf_df.empty:
                        continue  # Skip to the next iteration if the DataFrame is empty
                except pd.errors.EmptyDataError:
                    continue  # Skip to the next iteration if there are no columns to parse


                # Append the data to the merged DataFrame
                merged_df = pd.concat([merged_df, vcf_df], ignore_index=True)

            # Write the merged DataFrame to the output file
        
            return merged_df

        
        merged_vcf_df = merge_vcf_files(current_folder)
        print(merged_vcf_df)

        #

        try: 
            with open("${version}", 'r') as infile:
                version_list = infile.readlines()
                print(version_list)

            version_list = [x.strip() for x in version_list]
        except Exception as es:
            print(str(es))
            version_list = [""]


        merged_data["vcf"] =  merged_vcf_df.to_dict(orient="records")
        core = {"irma_vcf": {"data": merged_vcf_df.to_dict(orient="records"), "version": version_list}}

        output_path = os.path.join(f"${prefix}_irma_vcf.json")
        print(f"output_path: {output_path}")
        with open(output_path, "w") as f:
            json.dump(core, f, indent=2)   



"""
}
/* process_irma_fasta

Python script to look for the fasta in the folder, read them amend the headers and merge them into a single fasta file


input:
    tuple: sample name, fasta files, segment
    val: platform

output:
    tuple: sample name, fasta file

*/
process process_irma_fasta {
   input:
    tuple val(segment_prefix), val(segment)
    val(platform)
    val(sample_name)
    val(consensus_type) // e.g. "amended_consensus" or "ambigous_consensus"
    tuple val(prefix), path(fasta)

    output:
    tuple val(prefix), path("Infl_${prefix}_${platform}_${segment}_${consensus_type}.fasta"), emit: amended_consensus
    tuple val(prefix), path("Infl_${prefix}_${platform}_${segment}_${consensus_type}.fasta"), emit: fasta

    script:
    """
    #!/usr/bin/env python3
import os
import re
import tempfile

def merge_fasta_files(fasta_files, output_fasta, sample_name, platform, segment, update_ids):
    with open(output_fasta, "w") as output_handle:
        for i, fasta in enumerate(fasta_files):
            update_id = update_ids[i]
            with open(fasta, "r") as input_handle:
                for line in input_handle:
                    if line.startswith(">Infl_"):
                        output_handle.write(line)
                    elif line.startswith(">"):
                        line2 = line.strip().split("_")[-1]
                        if update_id == "":
                            new_id = f"Infl_{sample_name}_{platform}_{segment}_{line2}"
                        else:
                            new_id = f"Infl_{sample_name}_{platform}_{update_id}_{segment}_{line2}"
                        output_handle.write(f">{new_id}\\n")
                    else:
                        output_handle.write(line)

def get_update_id(filename):
    # Determine the update_id based on filename
    
    # Handle Influenza A with HA subtypes
    if "A_HA_H" in filename:
        match = re.search(r'A_HA_(H\\d+)', filename)
        if match:
            return match.group(1)  # Returns "H1", "H3", etc.
        return "HA"
    
    # Handle Influenza A with NA subtypes
    elif "A_NA_N" in filename:
        match = re.search(r'A_NA_(N\\d+)', filename)
        if match:
            return match.group(1)  # Returns "N1", "N2", etc.
        return "NA"
    
    # Handle Influenza B HA
    elif "B_HA" in filename:
        return "HA"
    
    # Handle Influenza B NA
    elif "B_NA" in filename:
        return "NA"
    
    # Handle other B segments (B_MP, B_NP, etc.)
    elif filename.startswith("B_"):
        # Extract segment name: B_MP.bam.fasta -> MP
        parts = filename.split('_')
        if len(parts) > 1:
            segment = parts[1].split('.')[0]  # Remove file extensions
            return segment
        return filename.split('_')[0]
    
    # Handle other A segments (A_MP, A_NP, A_NS, A_PA, A_PB1, A_PB2)
    elif filename.startswith("A_"):
        # Extract segment name: A_NP.fasta -> NP
        parts = filename.split('_')
        if len(parts) > 1:
            segment = parts[1].split('.')[0]  # Remove file extensions
            return segment
        return filename.split('_')[0]
    
    else:
        return filename.split('_')[0]

prefix = "${prefix}"
sample_name = "${sample_name}"
segment = "${segment}"
platform = "${platform}"
consensus_type = "${consensus_type}"
input_files = "${fasta}".split()

# Clean prefix to avoid "Infl_Infl_"
if prefix.startswith("Infl_"):
    clean_prefix = prefix[5:]
else:
    clean_prefix = prefix

if sample_name == "" or sample_name == prefix:
    sample_name = clean_prefix
    print(f"Sample name is empty, using prefix: {sample_name}")

# Collect update_ids for all files
update_ids = []
for fasta_path in input_files:
    base_filename = os.path.basename(fasta_path)
    print(f"Processing file: {base_filename}")
    
    # Use get_update_id function to extract segment identifier
    update_id = get_update_id(base_filename)
    
    # Handle special case for ambiguous consensus
    if "ambigous_consensus.fasta" in base_filename:
        update_id = ""
        print(f"Ambiguous consensus file detected: {base_filename}")
    
    update_ids.append(update_id)
    print(f"Segment identifier: {update_id}")

# Create final output file
output_fasta = f"Infl_{prefix}_{platform}_{segment}_{consensus_type}.fasta"

if len(input_files) > 1:
    print(f"{len(input_files)} files to merge into {output_fasta}")
    merge_fasta_files(input_files, output_fasta, sample_name, platform, segment, update_ids)
else:
    print(f"{len(input_files)} single file, processing into {output_fasta}")
    fasta_path = input_files[0]
    update_id = update_ids[0]
    
    with open(fasta_path, "r") as input_handle, open(output_fasta, "w") as output_handle:
        for line in input_handle:
            if line.startswith(">Infl_"):
                output_handle.write(line)
            elif line.startswith(">"):
                line2 = line.strip().split("_")[-1]
                if update_id == "":
                    new_id = f"Infl_{sample_name}_{platform}_{segment}_{line2}"
                else:
                    new_id = f"Infl_{sample_name}_{platform}_{update_id}_{segment}_{line2}"
                output_handle.write(f">{new_id}\\n")
            else:
                output_handle.write(line)

print(f"Output file created: {output_fasta}")
    """
}
