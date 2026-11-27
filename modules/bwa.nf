/* bwa_index: Construct FM-index for reference genome
homepage: http://bio-bwa.sourceforge.net/

input:
    tuple: sample prefix, reads
    str: extra parameters
output:
    tuple: sample prefix, reads
    tuple: sample name, file for json, version file
*/
process bwa_index {
    container "quay.io/biocontainers/bwa:0.7.17--pl5.22.0_2"
    input:
        tuple val(prefix), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}.{amb,ann,bwt,pac,sa}"), emit: index
        tuple val(prefix), path("${prefix}_bwa_index.json"), path("version.txt"), emit: for_json

    script:
        """
        bwa index ${extra_params} -p "${prefix}" "${reference}"
        touch "${prefix}_bwa_index.json"
        bwa 2>&1 | grep Version | awk '{print \$2}' > "version.txt"
        """
}

/* bwa_align: Alignment of sequences to reference genome
homepage: http://bio-bwa.sourceforge.net/

input:
    tuple: sample name, path to reads, reference genome name, path to indexed
        reference genome (bwa_index output together with reference genome name)
    str: extra parameters
output:
    tuple: sample name, consensus
    tuple: sample name, file for json, version file
*/
process bwa_align {
    container "quay.io/biocontainers/bwa:0.7.17--pl5.22.0_2"
    input:
        tuple val(prefix), path(reads), val(ref_prefix), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_align.sam"), emit: sam
        tuple val(prefix), path("${prefix}_bwa_align.json"), path("version.txt"), emit: for_json 
    
    script:
        """
        bwa mem \
        ${extra_params} \
        -t ${task.cpus} \
        ${ref_prefix} \
        ${reads} > "${prefix}_align.sam"
        touch "${prefix}_bwa_align.json"
        bwa 2>&1 | grep Version | awk '{print \$2}' > "version.txt"
        """
}

