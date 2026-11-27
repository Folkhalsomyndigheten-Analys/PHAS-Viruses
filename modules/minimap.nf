/* minimap2: A versatile pairwise aligner
homepage: https://github.com/lh3/minimap2

input:
    tuple: sample name, list of reads in fastq(.gz) format, reference in fasta format
    str: extra parameters
output:
    tuple: sample name, aligned reads in sam format
    tuple: sample name, file for json, version file
*/
process minimap2 {
    container "quay.io/biocontainers/minimap2:2.26--h7132678_0"
    input:
        tuple val(prefix), path(reads), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}.sam"), emit: aln
        tuple val(prefix), path("${prefix}_minimap2.json"), path("version.txt"), emit: for_json
    script:
        """
        minimap2 ${extra_params} \
            -t "${task.cpus}" \
            -ax map-ont \
            "${reference}" \
            "${reads}" > "${prefix}.sam"

        touch "${prefix}_minimap2.json"
        minimap2 --version > version.txt
        """
}

