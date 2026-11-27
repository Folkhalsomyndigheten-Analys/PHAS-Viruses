/* bamtobed: convert bam to bed
homepage: https://bedtools.readthedocs.io/en/latest/content/tools/bamtobed.html

input:
    tuple: sample name, path to file (.bam)
    str: extra parameters
output:
    tuple: sample name, path to file (.bed)
    tuple: sample name, file for json, version file
*/
process bamtobed {
    container "quay.io/biocontainers/bedtools:2.31.0--h468198e_0"
    input:
        tuple val(prefix), path(alignment)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}.bed"), emit: bed
        tuple val(prefix), path("${prefix}_bedtools_bamtobed.json"), path("version.txt"), emit: for_json
    script:
        """
        bedtools bamtobed ${extra_params} \
            -i ${alignment} > ${prefix}.bed

        touch "${prefix}_bedtools_bamtobed.json"

        bedtools --version > version.txt
        """
}

/* bedtocsv: convert .bed to .csv for nextclade
homepage: https://bedtools.readthedocs.io/en/latest/content/tools/getfasta.html

input:
    path: path to primer .bed file
    tuple: reference genome name, path to reference genome (.fasta)
    str: extra parameters
output:
    path: path to primer .csv file
    tuple: sample name, file for json, version file
*/
process bedtocsv {
    container "quay.io/biocontainers/bedtools:2.31.0--h468198e_0"
    input:
        path(primers)
        tuple val(ref_prefix), path(reference)
        val(extra_params)
    output:
        path("${primers.simpleName}.csv"), emit: csv
    script:
        """
        bedtools getfasta \
            ${extra_params} \
            -fi ${reference} \
            -bed ${primers} \
            -tab -name \
            -fo ${primers.simpleName}.txt
        awk '{print \"Country (institute),Gene,\"\$1\",\"\$2}' ${primers.simpleName}.txt | \
        awk 'BEGIN{print \"Country (Institute),Target,Oligonucleotide,Sequence\"}1' > ${primers.simpleName}.csv

        """
}

