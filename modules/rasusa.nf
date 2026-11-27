/* rasusa_coverage: Randomly subsample sequencing reads to a specified coverage
homepage: https://github.com/mbhall88/rasusa

input:
    tuple: sample name, path to reads (can be 1 fastq for SE or 2 for PE)
    val: genome size in base pairs
    val: target coverage depth
    str: extra parameters
output:
    tuple: sample name, path to subsampled reads
    tuple: sample name, file for json, version file
*/
process rasusa_coverage {
    container "quay.io/biocontainers/rasusa:2.1.0--h715e4b3_0"
    
    input:
        tuple val(prefix), path(reads)
        val(genome_size)
        val(target_coverage)
        val(extra_params)
    
    output:
        tuple val(prefix), path("${prefix}_subsampled*"), emit: reads
        tuple val(prefix), path("${prefix}_rasusa.json"), path("version.txt"), emit: for_json
    
    script:
        def is_paired = reads instanceof List && reads.size() == 2
        
        if (is_paired) {
            """
            rasusa reads \
                --coverage ${target_coverage} \
                --genome-size ${genome_size} \
                ${extra_params} \
                --seed 123 \
                -o ${prefix}_subsampled_R1.fastq.gz \
                -o ${prefix}_subsampled_R2.fastq.gz \
                ${reads[0]} ${reads[1]}
            
            touch "${prefix}_rasusa.json"
            rasusa --version >> version.txt
            
            echo "Subsampled to ${target_coverage}x coverage (genome: ${genome_size} bp)"
            """
        } else {
            """
            rasusa reads \
                --coverage ${target_coverage} \
                --genome-size ${genome_size} \
                ${extra_params} \
                --seed 123 \
                -o ${prefix}_subsampled.fastq.gz \
                ${reads}
            
            touch "${prefix}_rasusa.json"
            rasusa --version >> version.txt
            
            echo "Subsampled to ${target_coverage}x coverage (genome: ${genome_size} bp)"
            """
        }
}
