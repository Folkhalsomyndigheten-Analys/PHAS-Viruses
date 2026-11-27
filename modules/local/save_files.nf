/* save_consensus: simple process that publishes external consensus files

input:
    tuple: sample name, path to consensus
output:
    tuple: sample name, path to consensus
*/
process save_consensus {
    input:
        tuple val(prefix), path(consensus) 
    output:
        tuple val(prefix), path("${prefix}_consensus.fasta"), emit: consensus
    script:
        """
        echo "Saving consensus file"
        cp ${consensus} ${prefix}_consensus.fasta
        """
}

/* save_coverage: simple process that publishes external coverage files

input:
    tuple: sample name, path to coverage
output:
    tuple: sample name, path to coverage
*/
process save_coverage {
    input:
        tuple val(prefix), path(coverage) 
    output:
        tuple val(prefix), path("${prefix}_coverage.txt"), emit: coverage
    script:
        """
        echo "Saving coverage file"
        cp ${coverage} ${prefix}_coverage.txt
        """
}
