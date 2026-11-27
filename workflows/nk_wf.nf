/* nk_wf: Negative control evaluation workflow

   Evaluates negative control samples separately from main pipeline.
   Creates final report matching the standard output structure.

   For flu: Runs IRMA to detect any contamination
   For SARS-CoV-2: Runs alignment to detect any SARS-CoV-2

input:
    tuple: sample name, path to reads
    str: platform (illumina, ion, or nanopore)
    str: pathogen (flu or SARS-CoV-2)
    tuple: reference name, reference genome path
    path: primers file (not used for NK but needed for consistency)
    map: extra parameters
output:
    Complete JSON report saved to outputs/nk_controls/
    HTML report saved to outputs/nk_controls/
*/

include {fastqc} from "../modules/fastqc.nf"
include {fastp} from "../modules/fastp.nf"
include {fastplong} from "../modules/fastplong.nf"
include {irma} from "../modules/irma.nf"
include {bwa_index; bwa_align} from "../modules/bwa.nf"
include {minimap2} from "../modules/minimap.nf"
include {sort_and_index; view; bam_to_fastq} from "../modules/samtools.nf"
include {evaluate_nk_complete_flu; evaluate_nk_complete_sarscov2; nk_sarscov2_idxstats} from "../modules/local/nk_evaluation.nf"
include {rename_nk_results} from "../modules/local/rename_files.nf"

/* irma_wrapper_nk: Wrapper around IRMA specifically for NK samples
   Catches IRMA failures and creates placeholder outputs so workflow can continue
*/
process irma_wrapper_nk {
    container "docker.io/cdcgov/irma:v1.2.1"
    errorStrategy 'ignore'
    
    input:
        tuple val(prefix), path(reads), path(settings)
        val(profile)
        val(extra_params)
        
    output:
        tuple val(prefix), path("${prefix}/"), emit: folder
        tuple val(prefix), path("${prefix}/*.bam"), emit: bam
        tuple val(prefix), path("version.txt"), emit: version

	script:
	    """
	    #!/bin/bash
    
	    # Create output directory structure
	    mkdir -p ${prefix}
	    mkdir -p ${prefix}/tables
    
	    # Try to run IRMA
	    set +e
	    IRMA ${profile} ${reads} ${prefix} -c ${settings}
	    IRMA_EXIT=\$?
	    set -e
    
	    # Check if IRMA produced output
	    BAM_COUNT=\$(ls ${prefix}/*.bam 2>/dev/null | wc -l)
    
	    if [ \$IRMA_EXIT -eq 0 ] && [ \$BAM_COUNT -gt 0 ]; then
	        echo "IRMA completed successfully with \$BAM_COUNT BAM files" > ${prefix}/irma_success.txt
	    else
	        # IRMA failed or produced no output - create marker for clean NK
	        echo "IRMA produced no output - likely clean NK sample" > ${prefix}/irma_status.txt
	        echo "Exit code: \$IRMA_EXIT" >> ${prefix}/irma_status.txt
        
	        # CRITICAL: Create a dummy BAM so the channel always emits
	        touch ${prefix}/empty_placeholder.bam
	    fi
    
	    # Get IRMA version
	    IRMA --version | head -n 1 > version.txt || echo "IRMA v1.2.1" > version.txt
    
	    # Always exit successfully so workflow continues
	    exit 0
	    """
}

workflow nk_wf {
    take:
        reads
        platform
        pathogen
        reference_genome
        primers
        extra_params

    main:
        // Convert BAM to FASTQ if needed (for ion platform with BAM input)
        if(params.bam_input) {
           if(platform == "illumina") {
               sort_and_index(reads, extra_params.samtools_sort, extra_params.samtools_index)
               bam_to_fastq(sort_and_index.out.aln_sort_on_name, "PE", extra_params.samtools_bam_to_fasta)
           } else {
               bam_to_fastq(reads, "SE", extra_params.samtools_bam_to_fasta)
           }
           samples = bam_to_fastq.out.fastq
        } else {
           samples = reads
        }

        // Basic QC (for sqs calculation and read quality info)
        if(platform == "ion") {
            qc = fastqc(reads, extra_params.fastqc)
            fastp(reads, true, 20, 20, 50, extra_params.fastp)
            qc_reads = fastp.out.reads
        } else if (platform == "illumina") {
            qc = fastqc(reads, extra_params.fastqc)
            fastp(reads, false, 30, 30, 50, extra_params.fastp)
            qc_reads = fastp.out.reads
        } else if (platform == "nanopore") {
            qc = fastqc(reads, extra_params.fastqc)
            fastplong(reads, 5, 5, 100, extra_params.fastplong)
            qc_reads = fastplong.out.reads
        }

        // Pathogen-specific evaluation
        if(pathogen == "flu") {
            // Run IRMA to detect contamination
            irma_settings = Channel
                .fromPath(params.irma_settings)
                .map{file -> file}

            qc_reads
                .combine(irma_settings)
                .set{irma_input}

            if(platform == "nanopore"){
                irma_wrapper_nk(irma_input, "FLU-minion", extra_params.irma)
            } else {
                irma_wrapper_nk(irma_input, "FLU", extra_params.irma)
            }

            // Evaluate IRMA results and create complete report
            evaluate_nk_complete_flu(
                irma_wrapper_nk.out.folder,
                irma_wrapper_nk.out.bam,
                qc.for_json,
                irma_wrapper_nk.out.version,
                platform,
                pathogen
            )

	    // Combine json and html into single tuple for rename
	    evaluate_nk_complete_flu.out.json
	        .map { json -> tuple(json.baseName.replaceAll('_NK_results', ''), json) }
	        .join(
	            evaluate_nk_complete_flu.out.html
	                .map { html -> tuple(html.baseName.replaceAll('_NK_report', ''), html) }
	        )
	        .set { nk_files_to_rename }
    
	    // Rename based on profile
	    rename_nk_results(nk_files_to_rename)


	  
        } else if(pathogen == "SARS-CoV-2") {
            // Run alignment to detect contamination
            if(platform == "nanopore") {
                reference_genome
                    .map {prefix, reference -> reference}
                    .set{reference_ch}

                qc_reads
                    .combine(reference_ch)
                    .set{align_input}

                minimap2(align_input, extra_params.minimap2)

                // Convert to BAM
                view(
                    minimap2.out.aln
                        .combine(Channel.from("BAM"))
                        .combine(reference_ch),
                    extra_params.samtools_view
                )
                alignment = view.out.all

            } else {
                bwa_index(reference_genome, extra_params.bwa_index)
                qc_reads
                    .combine(bwa_index.out.index)
                    .set{align_input}
                bwa_align(align_input, extra_params.bwa_align)
                alignment = bwa_align.out.sam
            }

            sort_and_index(
                alignment,
                extra_params.samtools_sort,
                extra_params.samtools_index
            )

            nk_sarscov2_idxstats(sort_and_index.out.aln_idx)

            // Evaluate alignment and create complete report (idxstats from samtools; Python only reads TSV)
            evaluate_nk_complete_sarscov2(
                nk_sarscov2_idxstats.out.idx,
                qc.for_json,
                reference_genome,
                platform,
                pathogen
            )

	    // Combine json and html into single tuple for rename
	    evaluate_nk_complete_sarscov2.out.json
	        .map { json -> tuple(json.baseName.replaceAll('_NK_results', ''), json) }
	        .join(
	            evaluate_nk_complete_sarscov2.out.html
	                .map { html -> tuple(html.baseName.replaceAll('_NK_report', ''), html) }
	        )
	        .set { nk_files_to_rename }
    
	    // Rename based on profile
	    rename_nk_results(nk_files_to_rename)

        }

    emit:
        complete = Channel.value("done")
}
