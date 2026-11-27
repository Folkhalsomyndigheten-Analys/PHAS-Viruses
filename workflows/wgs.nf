/* wgs: whole genome sequence workflow

input:
    tuple: sample name, path to reads
    str: extra parameters
output:
    tuple: sample name, consensus sequence (.fa)
    tuple: sample name, coverage file (.txt)
    tuple: sample name, sqs value
    tuple: sample name, lqs value
    json: sample name, json file with all results
    json: sample name, qc json file
*/
include {sort_and_index; bam_to_fastq; view; depth} from "../modules/samtools.nf"
include {sqs; lqs} from "../modules/local/result_extractor.nf"
include {read_qc} from "./read_qc.nf"
include {assembly_wf} from "./assembly.nf"
include {primer_trimming} from "./primer_trimming.nf"
include {consensus_wf} from "./consensus.nf"
include {irma_coverage_mask} from "../modules/local/irma_coverage_mask.nf"
include {merge_irma_qc} from "../modules/local/irma_qc.nf"

workflow wgs_wf {
    take: 
        input
        extra_params
    main:
        // convert to fastq if needed
        if(params.bam_input) {
            if(params.platform ==~ /illumina/) {
                sort_and_index(input, extra_params.samtools_sort, extra_params.samtools_index)
                bam_to_fastq(sort_and_index.out.aln_sort_on_name, "PE", extra_params.samtools_bam_to_fasta)
            } else {
                bam_to_fastq(input, "SE", extra_params.samtools_bam_to_fasta)
            }
            samples = bam_to_fastq.out.fastq
        } else {
            samples = input
        }

        // read qc
        // TODO in read qc: support for hybrid data
        read_qc(
            samples, 
            params.platform,
            params.hostile_db,
            params.extra
        )
        
        // SQS score
        read_qc.out.qc_results
            .map{prefix,bfiles -> tuple(prefix,bfiles.findAll{it.extension.endsWith('zip')})}
            .set {fastqc_zip}

        sqs(fastqc_zip)

        // Create the json channel
        for_json = read_qc.out.json

        consensus_ch = Channel.empty()
        coverage_ch = Channel.empty()
        bam_ch = Channel.empty()
        lqs_ch = Channel.empty()

        // assembly or consensus generation
        if(params.mode == "assembly") {
            trimmed_reads = read_qc.out.filtered_reads
            assembly_wf(
                trimmed_reads,
                params.platform,
                params.extra
            )
            assembly_wf.out.view()
            for_json = for_json.join(assembly_wf.out.json)
        } else if(params.mode == "consensus") {
                if(!params.reference_genome ) {
                    log.error("--reference_genome not provided")
                    System.exit(1)
                } else {
                    reference = Channel
                        .fromPath(params.reference_genome)
                        .map{file -> tuple(file.simpleName, file)}
                }
  
            if(params.pathogen != "flu"){
                    if(params.primers.isEmpty()  ) {
                    log.error("--primers not provided")
                    System.exit(1)
                } else {
                    primers = Channel.fromPath(params.primers)
                    primers.view()
                }
                }else{
                    primers = Channel.from("")
                }

         
            // primer trimming
            primer_trimming(
                read_qc.out.filtered_reads, 
                params.platform,
                reference,
                primers, 
                params.mode,
                params.quality,
                params.extra
            )
            trimmed_reads = primer_trimming.out.trimmed_reads
            for_json = for_json.join(primer_trimming.out.json)
            bam_ch = primer_trimming.out.bam

            // Flu: per-sample IRMA_reference (BAM-matching contig names); SARS/RSV: broadcast global reference
            if (params.pathogen == "flu") {
                medaka_reference = primer_trimming.out.irma_reference
            } else {
                medaka_reference = primer_trimming.out.trimmed_reads
                    .combine(reference)
                    .map { sample_prefix, _reads, _ref_name, ref_file ->
                        tuple(sample_prefix, ref_file)
                    }
            }

            consensus_wf(
                trimmed_reads, 
                params.platform, 
                medaka_reference,
                params.min_variant_quality,
                params.min_read_depth,
                params.extra
            )
            
            for_json = for_json.join(consensus_wf.out.json)
            coverage_ch = consensus_wf.out.coverage

            lqs(consensus_wf.out.coverage)
            lqs_ch = lqs.out

            if (params.pathogen == "flu") {
                primer_trimming.out.irma_ambiguous_consensus
                    .join(primer_trimming.out.irma_coverage_tables)
                    .join(primer_trimming.out.irma_padded_consensus)
                    .join(primer_trimming.out.irma_reference)
                    .map { p, ambig, tables, padded, irma_ref ->
                        tuple(p, ambig, tables, padded, irma_ref)
                    }
                    .set { irma_mask_input }

                irma_coverage_mask(
                    irma_mask_input,
                    params.irma_mask_min_depth,
                    params.irma_mask_min_run,
                    params.irma_mask_pad_to_ref_len,
                    params.irma_use_padded_consensus,
                    params.irma_max_n_fraction,
                    params.irma_max_n_run
                )
                consensus_ch = irma_coverage_mask.out.consensus

                primer_trimming.out.irma_qc_tsv
                    .join(primer_trimming.out.irma_qc_json)
                    .join(irma_coverage_mask.out.mask_qc_tsv)
                    .map { p, qc_tsv, qc_json, mask_qc ->
                        tuple(p, qc_tsv, qc_json, mask_qc)
                    }
                    .set { irma_qc_merge_input }

                merge_irma_qc(irma_qc_merge_input)
                for_json = for_json.join(merge_irma_qc.out.json)
            } else {
                consensus_ch = consensus_wf.out.consensus_sequence
            }

        } // end consensus mode
    emit:
        consensus = consensus_ch
        coverage = coverage_ch
        sqs = sqs.out
        lqs = lqs_ch
        json = for_json
        qc_json = read_qc.out.qc_json
        bam = bam_ch
}

