/* concatenate: concatenate fastq.gz files

input:
    tuple: sample name, path to reads in fastq (also gz compressed)    
output:
    tuple: sample name, concatenated fastq.gz file
*/
process concatenate {
    input:
        tuple val(prefix), path(split_files) 
    output:
        tuple val(prefix), path("${prefix}.fastq.gz"), emit: fastq
    script:
        """
        cat ${split_files} > "${prefix}.fastq.gz"
        """
}
