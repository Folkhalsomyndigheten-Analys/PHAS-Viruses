/* Merge fasta

input:
    tuple: sample name, path to fasta
    val: platform
    
output:
    tuple: sample name, merged fasta
*/


    process merge_fasta {
    input:
        tuple val(prefix), path(fasta)
        val(platform) 

    output:
       
        tuple val(prefix), path("${prefix}/amended_consensus/*.fa"), emit: fasta


    script:
        """
        cat ${prefix}/amended_consensus/*.fa > "${prefix}_consensus.fa"

        """
}
