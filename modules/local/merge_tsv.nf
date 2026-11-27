/* merge_tsv: simple process that merges tsv files

input:
    tuple: sample name, tsv files
output:
    tuple: sample name, path merged tsv
*/
process merge_tsv {
    input:
        tuple val(sample_id), path(tsv)
    output:
        tuple val(sample_id), path("${sample_id}.tsv"), emit: tsv
    script:
        """
        awk 'FNR==1 && NR!=1 {next} {print}'  ${tsv.join(' ')} > ${sample_id}.tsv
        """
}


/* merge_json: simple process that merges json files from nextclade

input:
    tuple: sample name, json files
output:
    tuple: sample name, path merged json
*/
process merge_json {
    container "python:3.10.13"
    input:
        tuple val(sample_id), path(jsons)
    output:
        tuple val(sample_id), path("${sample_id}_nextclade_allsegments.json"), emit: json
    script:
    """
    #!/usr/bin/env python
    import copy
    import json
    import sys

    # from nextflow the list of jsons come as a big string
    # separated by spaces, we need to split each file into a list
    jsons = "${jsons}".split(" ")
   
    core = {}
    for json_file in jsons:
        print(json_file)
        with open(json_file, 'r') as infile:
            json_data = json.load(infile)
        name = json_file.split('/')[-1].split('.')[0]
        core[name] = json_data
    
    with open("${sample_id}_nextclade_allsegments.json", 'w') as outfile:
        json.dump(core, outfile, indent=2)

    """
}
