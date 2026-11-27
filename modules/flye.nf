/* flye: de novo assembler of long reads
homepage: https://github.com/fenderglass/Flye

input:
    tuple: sample name, reads in fastq or fasta format (also gz compressed)
    str: extra parameters 
output:
    tuple: sample name, contigs in fasta format
    tuple: sample name, file for json, version file
*/
process flye {
    container "quay.io/biocontainers/flye:2.9.2--py27hd63410e_0"
    input:
        tuple val(prefix), path(reads)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}.fasta"), emit: contigs
        tuple val(prefix), path("${prefix}_flye.json"), path("version.txt"), emit: for_json
    script:
        """
        flye \
            ${extra_params} \
            --threads ${task.cpus} \
            --nano-hq "${reads}" \
            --out-dir "${prefix}_results"

        mv "${prefix}_results/assembly.fasta" "${prefix}.fasta"
        # the flye docker seems to have permission issues
        # sometimes the folder can't be removed outside of docker
        rm -r "${prefix}_results"

        flye -v >> version.txt
        
        # no output, write an empty json
        touch "${prefix}_flye.json"
        """
}
