/* medaka: Create consensus sequences and variant calls from nanopore 
sequencing data using neural networks
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, reads and draft assembly in fasta or fastq format
    str: extra parameters
output:
    tuple: sample name, assembly in fasta format
    tuple: sample name, file for json, version file
*/
process medaka_polishing {
    container "quay.io/biocontainers/medaka:2.2.1--py310h237e959_0"
    stageInMode 'copy'
    // medaka downloads models to $HOME/.medaka/data; Nextflow runs as non-root
    beforeScript 'export HOME="${PWD}/.medaka_home" && mkdir -p "${HOME}"'

    input:
        tuple val(prefix), path(reads), path(assembly), val(model)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_assembly.fasta"), emit: assembly
        tuple val(prefix), path("${prefix}_medaka_polishing.json"), path("version.txt"), emit: for_json
    script:
        """
        sed -i 's/\\r//g; s/[[:space:]]*\$//' "${assembly}"

        medaka_consensus \
            ${extra_params} \
            -i "${reads}" \
            -d "${assembly}" \
            -m "${model}" \
            -o "${prefix}_results" \
            -t ${task.cpus}

        mv "${prefix}_results/consensus.fasta" "${prefix}_assembly.fasta"
        rm -rf "${prefix}_results"

        touch "${prefix}_medaka_polishing.json"
        medaka --version > version.txt
        """
}
process medaka_polishing_with_label {
    container "quay.io/biocontainers/medaka:2.2.1--py310h237e959_0"
    stageInMode 'copy'
    beforeScript 'export HOME="${PWD}/.medaka_home" && mkdir -p "${HOME}"'

    input:
        tuple val(prefix), path(reads), val(label), path(assembly), val(model)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_${label}_consensus.fasta"), emit: assembly
    script:
        """
        sed -i 's/\\r//g; s/[[:space:]]*\$//' "${assembly}"

        medaka_consensus \
            ${extra_params} \
            -i "${reads}" \
            -d "${assembly}" \
            -m "${model}" \
            -o "${prefix}_results" \
            -t ${task.cpus}

        mv "${prefix}_results/consensus.fasta" "${prefix}_${label}_consensus.fasta"

        """
}
/* medaka: Create consensus sequences from nanopore 
sequencing data using neural networks
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, reads and draft assembly in bam format
    str: extra parameters
output:
    tuple: sample name, consensus in hdf format 
    tuple: sample name, file for json, version file
*/
process medaka_consensus {
    container "quay.io/biocontainers/medaka:2.2.1--py310h237e959_0"
    stageInMode 'copy'
    beforeScript 'export HOME="${PWD}/.medaka_home" && mkdir -p "${HOME}"'

    input:
        tuple val(prefix), path(alignment), path(index), val(model)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_consensus.hdf"), emit: assembly
        tuple val(prefix), path("${prefix}_medaka_consensus.json"), path("version.txt"), emit: for_json
    script:
        """

        medaka inference \
            ${extra_params} \
            --model "${model}" \
            --threads ${task.cpus} \
            "${alignment}" \
            "${prefix}_consensus.hdf"

        touch "${prefix}_medaka_consensus.json"
        medaka --version > version.txt
        """
}

/* medaka: Create variant calls from nanopore 
sequencing data 
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, consensus assembly in hdf format
    str: extra parameters
output:
    tuple: sample name, variant calling in vcf format 
    tuple: sample name, file for json, version file
*/
process medaka_consensus_to_vcf {
    container "quay.io/biocontainers/medaka:2.2.1--py310h237e959_0"
    stageInMode 'copy'

    input:
        tuple val(prefix), path(consensus), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_consensus.vcf"), emit: consensus
        tuple val(prefix), path("${prefix}_medaka_variant.json"), path("version.txt"), emit: for_json
    script:
        """
        medaka vcf \
            ${extra_params} \
            "${consensus}" \
            "${reference}" \
            "${prefix}_consensus.vcf"

        touch "${prefix}_medaka_variant.json"
        medaka --version > version.txt
        """
}

/* medaka: Haploid variant calling
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, reads in fasta or fastq format, reference genome in 
    fasta format, model
    str: extra parameters
output:
    tuple: sample name, result files 
    tuple: sample name, file for json, version file
*/
process medaka_haploid_variant {
    container "quay.io/biocontainers/medaka:2.2.1--py310h237e959_0"
    stageInMode 'copy'
    beforeScript 'export HOME="${PWD}/.medaka_home" && mkdir -p "${HOME}"'

    input:
        tuple val(prefix), path(reads), path(reference), val(model)
        val(extra_params)
    output: 
        tuple val(prefix), path("${prefix}/*"), emit: results
        tuple val(prefix), path("${prefix}_medaka_haploid_variant.json"), path("version.txt"), emit: for_json
    script:
        """
        medaka_variant  \
            ${extra_params} \
            -t ${task.cpus} \
            -i "${reads}" \
            -r "${reference}" \
            -m "${model}" \
            -o "${prefix}"
        touch "${prefix}_medaka_haploid_variant.json"
        medaka --version > version.txt
        """
}

/* medaka: annotate vcf with read support
homepage: https://github.com/nanoporetech/medaka

input:
    tuple: sample name, calls in vcf format, reference in fasta format, alignments in bam format
    str: extra parameters
output:
    tuple: sample name, annotated calls in vcf format
    tuple: sample name, file for json, version file
*/
process medaka_annot {
    container "quay.io/biocontainers/medaka:2.2.1--py310h237e959_0"
    stageInMode 'copy'

    input:
        tuple val(prefix), path(vcf), path(reference), path(alignment), path(index)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}.annot.vcf"), emit: vcf
        tuple val(prefix), path("${prefix}_medaka_annotate.json"), path("version.txt"), emit: for_json
    script:
        """
        medaka tools annotate \
            ${extra_params} \
            "${vcf}" "${reference}" "${alignment}" "${prefix}.annot.vcf"
        touch "${prefix}_medaka_annotate.json"
        medaka --version > version.txt
        """
}
