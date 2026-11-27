/* fastplong: a ultra-fast FASTQ preprocessor for long reads
homepage: https://github.com/OpenGene/fastplong

input:
    tuple: sample name, path to reads in fastq(.gz) format
    int: mean quality threshold for sliding window
    int: mean quality threshold for individual bases
    int: minimum length for keeping a sequence
    str: extra parameters
output:
    tuple: sample name, file of processed reads in fastq.gz format
    tuple: sample name, json report file, version file
*/
process fastplong {
    container "quay.io/biocontainers/fastplong:0.4.1--h224cc79_0"
    input:
        tuple val(prefix), path(reads)
        val(trim)
        val(filter)
        val(len)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_fastplong.fastq.gz"), emit: reads
        tuple val(prefix), path("${prefix}_fastplong.json"), path("version.txt"), emit: for_json
    script:
        """
        fastplong \
            ${extra_params} \
            -w "${task.cpus}" \
            -q "${filter}" \
            -l "${len}" \
            -M "${trim}" \
            -i "${reads}" \
            -o "${prefix}_fastplong.fastq.gz"
        mv fastplong.json "${prefix}_fastplong.json"
        fastplong --version 2>&1 | tee version.txt
        """
}
