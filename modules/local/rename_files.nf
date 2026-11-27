/* rename_files

Python script to look for the files in the folder and merge them into a single json file

input:
    path: folder
    tuple: sample name,segment
    val platform
output:
    tuple: sample name, json file

*/
process rename_files {
    container "python:3.11"

    input:
        tuple val(prefix),path(folder)
        tuple val(prefix2), val(segment)
        val(platform)
    
    output:
        tuple val(prefix), path("${folder}_renamed"), emit: renamed_folder
        tuple val(prefix), path("${folder}_renamed/tables/"), emit: renamed_table_folder
        tuple val(prefix), path("${prefix}_renamed/tables/*.txt"), emit: tables
        tuple val(prefix), path("${prefix}_renamed/*.vcf"), emit: vcf
        tuple val(prefix), path("${prefix}_renamed/*.bam"), emit: bam

    script:
    """
    #!/usr/bin/env python3
    import os
    import shutil

    # Define the input and output folders
    input_folder = "${folder}/"
    output_folder = "${folder}_renamed/"

    tables_folder = "${folder}/tables/"
    tablesoutput_folder = "${folder}_renamed/tables/"

    prefix = "${prefix}"
    platform = "${platform}"
    segment = "${segment}"

    # Create the output folder
    os.makedirs(output_folder, exist_ok=True)
    os.makedirs(tablesoutput_folder, exist_ok=True)

    def get_update_id(filename, segment_type):
        # Determine the update_id based on filename and segment type
        if filename.startswith("A_HA"):
            return "HA"
        elif filename.startswith("A_NA"):
            return "NA"
        elif filename.startswith("B_HA"):
            return "HA"
        elif filename.startswith("B_NA"):
            return "NA"
        elif filename.startswith("B_"):
            # For other B segments (B_MP, B_NP, etc.)
            return filename.split('_')[1].split('.')[0]
        elif filename.startswith("A_"):
            # For other A segments (A_MP, A_NP, etc.)
            return filename.split('_')[1].split('.')[0]
        else:
            return filename.split('_')[0]

    # Process main folder files
    for filename in os.listdir(input_folder):
        old_path = os.path.join(input_folder, filename)
        if os.path.isfile(old_path):
            update_id = get_update_id(filename, segment)
            
            # Create new filename
            new_filename = f"Infl_{prefix}_{platform}_{update_id}_{segment}_{filename}"
            new_path = os.path.join(output_folder, new_filename)

            # Copy the file with the new name
            shutil.copy2(old_path, new_path)

    # Process tables folder files
    for filename in os.listdir(tables_folder):
        old_path = os.path.join(tables_folder, filename)
        if os.path.isfile(old_path):
            update_id = get_update_id(filename, segment)

            # Create new filename
            new_filename = f"Infl_{prefix}_{platform}_{update_id}_{segment}_{filename}"
            new_path = os.path.join(tablesoutput_folder, new_filename)

            # Copy the file with the new name
            shutil.copy2(old_path, new_path)

    print("Files renamed successfully. New files are in:", output_folder)
    print("Renamed files:")
    os.system(f"ls -l {output_folder}")

    print("Renamed table files:")
    os.system(f"ls -l {tablesoutput_folder}")
    """
}

/* rename_results: Renames result files based on profile
   For prod (automated): replaces sample prefix with "NGS_" to create generic "NGS_results.json"
   For prod_manual: keeps original naming with sample prefix

input:
    tuple: sample name, path to results json file
output:
    tuple: sample name, path to renamed results json file
*/
process rename_results {
    publishDir params.output, mode: "copy", overwrite: true, saveAs: { filename ->
        if (workflow.profile.contains('prod') && !workflow.profile.contains('prod_manual')) {
            // Automated mode: replace sample prefix with NGS_
            // e.g., "Infl_NA101G-2025_results.json" -> "NGS_results.json"
            def parts = filename.tokenize('_')
            if (parts.size() > 1) {
                return "NGS_" + parts[-1]  // Get the last element and prepend NGS_ (e.g., "NGS_results.json")
            } else {
                return filename  // If no underscore, keep as is
            }
        } else {
            // Manual mode: keep original name
            return filename
        }
    }
    
    input:
        tuple val(prefix), path(json)
    
    output:
        tuple val(prefix), path("${json}"), emit: json
    
    script:
    """
    # Just pass through - renaming happens in publishDir
    echo "File will be published as appropriate for profile: ${workflow.profile}"
    """
}

/* rename_reports: Renames HTML report files based on profile
   For prod (automated): replaces sample prefix with "NGS_" to create generic "NGS_report.html"
   For prod_manual: keeps original naming with sample prefix

input:
    tuple: sample name, path to HTML report file
output:
    tuple: sample name, path to renamed HTML report file
*/
process rename_reports {
    publishDir params.output, mode: "copy", overwrite: true, saveAs: { filename ->
        if (workflow.profile.contains('prod') && !workflow.profile.contains('prod_manual')) {
            // Automated mode: replace sample prefix with NGS_
            // e.g., "test_PHAS-Viruses_amplicon_1b_report.html" -> "NGS_report.html"
            def parts = filename.tokenize('_')
            if (parts.size() > 1) {
                return "NGS_" + parts[-1]  // Get the last element and prepend NGS_ (e.g., "NGS_report.html")
            } else {
                return filename  // If no underscore, keep as is
            }
        } else {
            // Manual mode: keep original name
            return filename
        }
    }
    
    input:
        tuple val(prefix), path(html)
    
    output:
        tuple val(prefix), path("${html}"), emit: html
    
    script:
    """
    # Just pass through - renaming happens in publishDir
    echo "HTML file will be published as appropriate for profile: ${workflow.profile}"
    """
}

/* rename_nk_results: Renames NK result files based on profile
   For prod (automated): replaces sample prefix with "NGS_" to create generic "NGS_results.json" and "NGS_report.html"
   For prod_manual: keeps original naming with sample prefix

input:
    tuple: sample name, path to NK json file, path to NK html file
output:
    tuple: sample name, path to json file (renamed via publishDir)
    tuple: sample name, path to html file (renamed via publishDir)
*/
process rename_nk_results {
    publishDir params.output, mode: "copy", overwrite: true, saveAs: { filename ->
        if (workflow.profile.contains('prod') && !workflow.profile.contains('prod_manual')) {
            // Automated mode: replace sample prefix with NGS_
            // "Infl_NKB_250909_NK_results.json" -> "NGS_results.json"
            // "test_PHAS-Viruses_amplicon_1b_report.html" -> "NGS_report.html"
            if (filename.endsWith('_NK_results.json')) {
                return "NGS_results.json"
            } else if (filename.endsWith('.html')) {
                // Extract the last part after the last underscore and prepend NGS_
                def parts = filename.tokenize('_')
                if (parts.size() > 1) {
                    return "NGS_" + parts[-1]  // e.g., "NGS_report.html"
                } else {
                    return filename  // If no underscore, keep as is
                }
            } else {
                return filename
            }
        } else {
            // Manual mode: keep original name
            return filename
        }
    }
    
    input:
        tuple val(prefix), path(json), path(html)
    
    output:
        tuple val(prefix), path("${json}"), emit: json
        tuple val(prefix), path("${html}"), emit: html
    
    script:
    """
    # Just pass through - renaming happens in publishDir
    echo "NK files will be published as appropriate for profile: ${workflow.profile}"
    echo "JSON: ${json}"
    echo "HTML: ${html}"
    """
}
