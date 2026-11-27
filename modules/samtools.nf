/* sort_and_index: sort alignments by position and by read name; create index on 
alignments sorted by position
homepage: 
    http://www.htslib.org/doc/samtools-sort.html
    http://www.htslib.org/doc/samtools-index.html

input:
    tuple: sample name, path to aligned reads (.bam)
    str: extra parameters for sort function
    str: extra parameters for index function
output:
    tuple: sample name, path to sorted reads (.bam), path to index (.bai)
    tuple: sample name, file for json, version file
*/
process sort_and_index {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(alignment)
        val(extra_params_sort)
        val(extra_params_index)
    output:
        tuple val(prefix), path("${prefix}_sorted.bam"), path("${prefix}_sorted.bam.bai"), emit: aln_idx
        tuple val(prefix), path("${prefix}_samtools_sort_index.json"), path("version.txt"), emit: for_json
    script:
        """
        samtools sort \
            ${extra_params_sort} \
            -@ ${task.cpus} \
            ${alignment} \
            -o "${prefix}_sorted.bam"
        
        samtools index \
            ${extra_params_index} \
            -@ ${task.cpus} \
            "${prefix}_sorted.bam"

        touch "${prefix}_samtools_sort_index.json"
        samtools --version | head -n 1 > version.txt
        """
}

/* collate: shuffles and groups reads together by their names
homepage: http://www.htslib.org/doc/samtools-collate.html

input:
    tuple: sample name, path to aligned reads (.bam, .sam or .cram)
    str: extra parameters
output:
    tuple: sample name, path to collated alignment (.bam)
    tuple: sample name, file for json, version file
*/
process collate {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(alignment)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_collated.bam"), emit: bam
        tuple val(prefix), path("${prefix}_samtools_collate.json"), path("version.txt"), emit: for_json
    script:
        """
        samtools collate \
            ${extra_params} \
            -@ task.cpus \
            -o ${prefix}_collated.bam \
            ${alignment}

        touch "${prefix}_samtools_collate.json"
        samtools --version | head -n 1 > version.txt
        """
}

/* view: view and convert sam/bam/cram files
homepage: http://www.htslib.org/doc/samtools-view.html

input:
    tuple: sample name, path to alignment (.sam/.bam/.cram), output format 
    ("SAM", "BAM", or "CRAM"), path: path to reference (.fasta)
    str: extra parameters
output:
    tuple: sample name, path to converted alignment (.sam/.bam/.cram)
    tuple: sample name, file for json, version file
*/
process view {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(alignment), val(output_format), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}.{sam,bam,cram}"), emit: all
        tuple val(prefix), path("${prefix}_samtools_view.json"), path("version.txt"), emit: for_json
    script:
        if ("${output_format}" == "SAM") {
            cmd_out = "-o \"${prefix}.sam\"" 
        } else if ("${output_format}" == "BAM") {
            cmd_out = "-b -o \"${prefix}.bam\""
        } else if ("${output_format}" == "CRAM") {
            cmd_out = "-C -T \"${reference}\" -o \"${prefix}.cram\""
        }
        """
        samtools view \
            ${extra_params} \
            -@ ${task.cpus} \
            ${cmd_out} \
            "${alignment}"

        touch "${prefix}_samtools_view.json"
        samtools --version | head -n 1 > version.txt
        """
}

/* bam_to_fastq: Converts a BAM file to FASTQ
homepage: http://www.htslib.org/doc/samtools-fasta.html

input:
    tuple: sample name, path to bam file
    str: extra parameters
output:
    tuple: sample name, path to R1 and R2 files
    tuple: sample name, file for json, version file
*/
process bam_to_fastq {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(alignment)
        val(read_type)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}*.fastq.gz"), emit: fastq
        tuple val(prefix), path("${prefix}_samtools.json"), path("version.txt"), emit: for_json
    script:
        // set parameters depending on paired or single
        def paired_end = "${read_type}" == "PE"
        def output_reads = paired_end ? "-1 \"${prefix}_R1.fastq.gz\" -2 \"${prefix}_R2.fastq.gz\" -s singleton_reads.fastq.gz" : "-0 \"${prefix}.fastq.gz\""
        """
        samtools \
            fastq \
            ${extra_params} \
            -@ ${task.cpus} \
            "${alignment}" \
            $output_reads \
            -n

        touch "${prefix}_samtools.json"
        samtools --version | head -n 1 > version.txt
        """
}

/* bam_to_fasta: Converts a BAM file to FASTA
homepage: http://www.htslib.org/doc/samtools-fasta.html

input:
    tuple: sample name, path to bam file
    str: extra parameters
output:
    tuple: sample name, path to R1 and R2 files
    tuple: sample name, file for json, version file
*/
process bam_to_fasta {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(alignment)
        val(extra_params)
    output:
        tuple val(prefix), path("${alignment}.fasta"), emit: fasta
        tuple val(prefix), path("${prefix}_samtools_bam_to_fasta.json"), path("version.txt"), emit: for_json
    script:
        """
        samtools fasta \
            ${extra_params} \
            "${alignment}" \
            -0 "${alignment}.fasta" \

        touch "${prefix}_samtools_bam_to_fasta.json"
        samtools --version | head -n 1 > version.txt
        """
}

/* samtools depth: get coverage information
homepage: http://www.htslib.org/doc/samtools-fasta.html

input:
    tuple: sample name, path to bam file, path to index
    str: extra parameters
output:
    tuple: sample name, file containing coverage information
    tuple: sample name, file for json, version file
*/
process depth {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    containerOptions '-u $(id -u):$(id -g)'
    input:
        tuple val(prefix), path(alignment), path(index)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_coverage.txt"), emit: coverage
        tuple val(prefix), path("${prefix}_coverage.txt"), path("version.txt"), emit: for_json
    script:
        """
        samtools depth \
            ${extra_params} \
            -a \
            -o "${prefix}_coverage.txt" \
            "${alignment}"

        samtools --version | head -n 1 > version.txt
        """
}

/* mpileup: produce "pileup" textual format from an alignment
homepage: http://www.htslib.org/doc/samtools-mpileup.html

input:
    tuple: sample name, path to sorted alignment (.bam), path to index (.bam.bai),
        reference name, path to reference file (.fasta)
    boolean: true if pileup of entire reference genome
    str: extra parameters
output:
    tuple: sample name, path to pileup
    tuple: sample name, file for json, version file
*/
process mpileup {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(alignment), path(index), val(ref_prefix), path(reference)
        val(full_genome)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_pileup.txt"), emit: txt
        tuple val(prefix), path("${prefix}_pileup.txt"), path("version.txt"), emit: for_json
    script:
        def full_genome_opt = "${full_genome}".toBoolean() ? "-aa -A -B" : ""
        """
        samtools mpileup \
            ${extra_params} \
            $full_genome_opt \
            --fasta-ref "${reference}" \
            --output "${prefix}_pileup.txt" \
            "${alignment}"

        samtools --version | head -n 1 > version.txt
        """
}

/* ampliconclip: clips the end of read alignments if they intersect with regions
defined in a BED file
homepage: http://www.htslib.org/doc/samtools-ampliconclip.html

input:
    tuple: sample name, path to sorted alignment (.bam), path to index 
    (.bam.bai), path to file with primers (.bed)
    str: extra parameters
output:
    tuple: sample name, path to clipped reads
    tuple: sample name, file for json, version file
*/
process ampliconclip {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(alignment), path(index), path(primers)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_clipped.bam"), emit: bam
        tuple val(prefix), path("${prefix}_samtools_ampliconclip.json"), path("version.txt"), emit: for_json
    script:
        """        
        samtools ampliconclip \
            ${extra_params} \
            -o "${prefix}_clipped.bam" \
            -b "${primers}" \
            "${alignment}"

        touch "${prefix}_samtools_ampliconclip.json"
        samtools --version | head -n 1 > version.txt
        """
}

/* ampliconstats: produces statistics from amplicon sequencing alignment file
homepage: http://www.htslib.org/doc/samtools-ampliconstats.html

input:
    tuple: sample name, path to alignment (.bam), path to index (.bam.bai), path
    to primers (.bed)
    str: extra parameters
output:
    tuple: sample name, path to results file
    tuple: sample name, file for json, version file
*/
process ampliconstats {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(alignment), path(index), path(primers)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_ampstats.txt"), emit: txt
        tuple val(prefix), path("${prefix}_ampstats.txt"), path("version.txt"), emit: for_json
    script:
        """
        samtools ampliconstats \
            ${extra_params} \
            -o "${prefix}_ampstats.txt" \
            "${primers}" \
            "${alignment}"
        
        samtools --version | head -n 1 > version.txt
        """
}

/* tabix: creates and index from tab separated files
homepage: http://www.htslib.org/doc/tabix.html

input:
    tuple: sample name, path to variant file (.vcf) 
    str: extra parameters
output:
    tuple: sample name, path to compressed and indexed vcf (.vcf.gz)
    tuple: sample name, file for json, version file
*/
process tabix {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(vcf_file)
        val(extra_params)
    output:
        tuple val(prefix), path("${vcf_file}.gz"), path("${vcf_file}.gz.tbi"), emit: indexed
        tuple val(prefix), path("${prefix}_tabix.json"), path("version.txt"), emit: for_json
    script:
        """
        bgzip -c ${vcf_file} > "${vcf_file}.gz"
        tabix \
            ${extra_params} \
            -f \
            -p vcf "${vcf_file}.gz"

        touch "${prefix}_tabix.json"
        tabix --version | head -n 1 > version.txt
        """
}

/* faidx: creates an index for reference fasta files
homepage: http://www.htslib.org/doc/faidx.html

input:
    tuple: sample name, path to reference file (.fasta)
    str: extra parameters
output:
    tuple: sample name, path to reference file (.fasta), path to reference 
           index file (.fasta.fai)
    tuple: sample name, file for json, version file
*/
process faidx {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path(reference), path("${reference}.fai"), emit: index
        tuple val(prefix), path("${prefix}_samtools_faidx.json"), path("version.txt"), emit: for_json
    script:
        """
        samtools faidx \
            ${extra_params} \
            ${reference} \
            -o "${reference}.fai"

        touch "${prefix}_samtools_faidx.json"
        samtools --version | head -n 1 > version.txt
        """
}

/* idxstats: reports alignment summary statistics
homepage: http://www.htslib.org/doc/samtools-idxstats.html

input:
    tuple: sample name, path to sorted, path to index
    str: extra parameters
output:
    tuple: sample name, path to text-file
    tuple: sample name, file for json, version file
*/
process idxstats {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(sorted), path(indexfile)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}.txt"), emit: txt
        tuple val(prefix), path("${prefix}.txt"), path("version.txt"), emit: for_json
    script:
        """
        samtools idxstats \
            ${extra_params} \
            ${sorted} > ${prefix}.txt

        samtools --version | head -n 1 > version.txt
        """
}


/* samtools merge: merge multiple bam files into one
homepage: https://www.htslib.org/doc/1.10/samtools-merge.html

input:
    tuple: sample name, path to bam files
    str: extra parameters merge
    str: extra parameters index
output:
    tuple: sample name, merged bam, index
    tuple: sample name, file for json, version file
*/
process merge_and_index {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(bam_files)
        val(extra_params_merge)
        val(extra_params_index)
    output:
        tuple val(prefix), path("${prefix}_merged.bam"), path("${prefix}_merged.bam.bai"), emit: merged
        tuple val(prefix), path("${prefix}_samtools_merge.json"), path("version.txt"), emit: for_json

    script:
        """
        samtools merge  ${extra_params_merge} -o ${prefix}_merged.bam ${bam_files}
        samtools index  ${extra_params_index} ${prefix}_merged.bam
        samtools --version | head -n 1 > version.txt
        touch "${prefix}_samtools_merge.json"
        """
}

/* merge_sort_index: merge multiple bam files, sort them and create an index
homepage: https://www.htslib.org/doc/1.10/samtools-merge.html
input:
    tuple: sample name, path to bam files
    str: extra parameters for merge
    str: extra parameters for sort
    str: extra parameters for index
output:
    tuple: sample name, merged bam, index
    tuple: sample name, file for json, version file
*/
process merge_sort_index {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    input:
        tuple val(prefix), path(bam_files)
        val(extra_params_merge)
        val(extra_params_sort)
        val(extra_params_index)
    output:
        tuple val(prefix), path("${prefix}_merged.bam"), path("${prefix}_merged.bam.bai"), emit: merged
        tuple val(prefix), path("${prefix}_samtools_merge.json"), path("version.txt"), emit: for_json

    script:
        """
        samtools merge  ${extra_params_merge} -o ${prefix}_merged.bam ${bam_files}
        samtools sort  ${extra_params_sort} -o ${prefix}_merged.bam ${prefix}_merged.bam 
        samtools index  ${extra_params_index} ${prefix}_merged.bam
        samtools --version | head -n 1 > version.txt
        touch "${prefix}_samtools_merge.json"
        """
}

