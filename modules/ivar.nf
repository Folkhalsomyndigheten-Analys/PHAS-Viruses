/* trim: trim primer sequences
homepage: https://andersen-lab.github.io/ivar/html/manualpage.html

input:
    tuple: sample name, path to sorted alignment (.bam), path to index 
    (.bam.bai), path to primers (.bed)
    val: minimum quality threshold for sliding window to pass
    str: extra parameters
output:
    tuple: sample name, trimmed alignment (.bam)
    tuple: sample name, file for json, version file
*/
process trim {
    container "quay.io/biocontainers/ivar:1.4.2--h6b7c446_0"
    input:
        tuple val(prefix), path(alignment), path(index), path(primers)
        val(quality)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_trimmed.bam"), emit: bam
        tuple val(prefix), path("${prefix}_ivar_trim.json"), path("version.txt"), emit: for_json
    script:
        """
        ivar trim ${extra_params} \
            -i "${alignment}" \
            -b "${primers}" \
            -q "${quality}" \
            -p "${prefix}_trimmed"

        touch "${prefix}_ivar_trim.json"
        ivar version | head -n 1 > version.txt
        """
}

/* variants: call variants
homepage: https://andersen-lab.github.io/ivar/html/manualpage.html

input:
    tuple: sample name, path to mpileup output (.txt)
    tuple: reference name, path to reference (.fasta)
    str: extra parameters
output:
    tuple: sample name, path to results (.tsv)
    tuple: sample name, file for json, version file
*/
/* TODO: check how options for mpileup affects the variant calling. With test 
data, it doesn't seem to matter but with actual data it might */
process variants {
    container "quay.io/biocontainers/ivar:1.4.2--h6b7c446_0"
    input:
        tuple val(prefix), path(pileup)
        tuple val(ref_prefix), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_variants.tsv"), emit: variants
        tuple val(prefix), path("${prefix}_ivar_variants.json"), path("version.txt"), emit: for_json
    script:
        """
        cat "${pileup}" |\
        ivar variants ${extra_params} \
            -p "${prefix}_variants" \
            -r "${reference}"

        touch "${prefix}_ivar_variants.json"
        ivar version | head -n 1 > version.txt
        """
}

/* filtervariants: get an intersection of variants (in .tsv files) called from 
any number of replicates or from different samples using the same reference 
sequence
homepage: https://andersen-lab.github.io/ivar/html/manualpage.html

input:
    tuple: sample name, path to variant files of replicates (.tsv, 'variants' 
    process output)
    str: extra parameters
output:
    tuple: sample name, path to filtered variant file (.tsv)
    tuple: sample name, file for json, version file
*/
process filtervariants {
    container "quay.io/biocontainers/ivar:1.4.2--h6b7c446_0"
    input:
        tuple val(prefix), path(variants)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_filtered.tsv"), emit: filtered
        tuple val(prefix), path("${prefix}_ivar_filtervariants.json"), path("version.txt"), emit: for_json
    script:
        """
        ivar filtervariants ${extra_params} \
            -p "${prefix}_filtered" \
            ${variants}

        touch "${prefix}_ivar_filtervariants.json"

        ivar version | head -n 1 > version.txt
        """
}

/* consensus: generate a consensus sequence from an aligned BAM file
homepage: https://andersen-lab.github.io/ivar/html/manualpage.html

input:
    tuple: sample name, path to pileup file (.txt)
    str: extra parameters
output:
    tuple: sample name, path to consensus sequence (.fa)
    tuple: sample name, path to quality report (.txt)
    tuple: sample name, file for json, version file
*/
process consensus {
    container "quay.io/biocontainers/ivar:1.4.2--h6b7c446_0"
    input:
        tuple val(prefix), path(pileup)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_consensus.fasta"), emit: consensus
        tuple val(prefix), path("${prefix}.qual.txt"), emit: report
        tuple val(prefix), path("${prefix}_ivar_consensus.json"), path("version.txt"), emit: for_json
    script:
        """
        cat "${pileup}" | \
        ivar consensus ${extra_params} \
            -p "${prefix}"
        mv "${prefix}.fa" "${prefix}_consensus.fasta"

        touch "${prefix}_ivar_consensus.json"
        ivar version | head -n 1 > version.txt
        """
}

/* getmasked: get primers with mismatches to the reference sequence
homepage: https://andersen-lab.github.io/ivar/html/manualpage.html

input:
    tuple: sample name, path to file with variant information (.tsv, output from
    filtervariants or variants processes)
    tuple: primer set name, path to primer file (.bed), path to file with pair
    information (.tsv)
    str: extra parameters
output:
    tuple: sample name, path to results file
    tuple: sample name, file for json, version file
*/
process getmasked {
    container "quay.io/biocontainers/ivar:1.4.2--h6b7c446_0"
    input:
        tuple val(prefix), path(variants)
        tuple val(primer_prefix), path(primers), path(pair_information)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_primer_mismatches.txt"), emit: mismatches
        tuple val(prefix), path("${prefix}_ivar_getmasked.json"), path("version.txt"), emit: for_json
    script:
        """
        ivar getmasked ${extra_params} \
            -i ${variants} \
            -b ${primers} \
            -f ${pair_information} \
            -p ${prefix}_primer_mismatches.txt

        touch "${prefix}_ivar_getmasked.json"
        ivar version | head -n 1 > version.txt
        """
}

/* removereads: remove reads associated with mismatched primer indices
homepage: https://andersen-lab.github.io/ivar/html/manualpage.html

input:
    tuple: sample name, path to sorted alignment (.bam), path to index (.bai), 
    path to file with primers with mismatches (.txt, output from getmasked 
    process)
    tuple: primer set name, path to primers (.bed)
    str: extra parameters
output:
    tuple: sample name, path to file with reads removed (.bam)
    tuple: sample name, file for json, version file
*/
process removereads {
    container "quay.io/biocontainers/ivar:1.4.2--h6b7c446_0"
    input:
        tuple val(prefix), path(alignment), path(idx), path(primers_remove)
        tuple val(primer_prefix), path(primers)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_masked.bam"), emit: bam
        tuple val(prefix), path("${prefix}_ivar_removereads.json"), path("version.txt"), emit: for_json
    script:
        """
        ivar removereads ${extra_params} \
            -i "${alignment}" \
            -b "${primers}" \
            -t "${primers_remove}" \
            -p "${prefix}_masked.bam"

        touch "${prefix}_ivar_removereads.json"
        ivar version | head -n 1 > version.txt
        """
}

/* version: get version
homepage: https://andersen-lab.github.io/ivar/html/manualpage.html

output:
    path to file (.txt)
*/
process version {
    container "quay.io/biocontainers/ivar:1.4.2--h6b7c446_0"
    output:
        path("ivar_version.txt")
    script:
        """
        ivar version > ivar_version.txt
        """
}

