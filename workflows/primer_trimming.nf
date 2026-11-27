/* primer_trimming: trim primer sequences from reads

input:
    tuple: sample name, path to reads
    str: platform (either of 'illumina', 'ion', or 'nanopore')
    tuple: reference genome name, path to reference genome
    path: path to primer file (.bed)
    str: mode (either 'assembly' or 'consensus')
    int: quality threshold for trimming
    str: extra parameters
output:
    tuple: sample name, path to trimmed reads (.bam if params.mode = 'consensus' 
    or .fastq if params.mode = 'assembly')
    tuple: sample name, json file with all results
*/

include {bwa_index; bwa_align} from "../modules/bwa.nf"
include {bcftools_consensus_irma;
	remove_missing_aq; 
        filter_variants; 
        bcftools_merge; 
        bcftools_index} from "../modules/bcftools.nf"
include {sanitize_irma_vcf} from "../modules/local/sanitize_irma_vcf.nf"

include {minimap2} from "../modules/minimap.nf"
include {sort_and_index; bam_to_fastq; view; ampliconclip; merge_and_index; tabix} from "../modules/samtools.nf"
include {irma;
        process_irma_tables2json; 
        process_irma_vcf2json;
        process_irma_fasta as process_irma_fasta; //avoids duplicate process name warning
        process_irma_fasta as process_bcf_fasta} from "../modules/irma.nf"
include {trim} from "../modules/ivar.nf"

include {results2json as bwa2json; 
            results2json as bcftools2json; 
            results2json as minimap2json; 
            results2json as irma2json} from "../modules/results2json.nf"

include {flu_segment_typer; bcf_results} from "../modules/local/result_extractor.nf"
include {merge_fasta} from "../modules/local/merge_fasta.nf"
include {rename_files} from "../modules/local/rename_files.nf"
include {bgzip} from "../modules/local/bgzip.nf"
include {irma_qc} from "../modules/local/irma_qc.nf"

workflow primer_trimming {
    take:
        reads
        platform
        reference_genome
        primers
        mode
        quality
        extra_params
    main:
	// Force sequential execution - process one sample completely before next
        reads
            .buffer(size: 1, remainder: true)
            .flatMap { it }
            .set { reads_sequential }

        irma_reference_ch = Channel.empty()
        irma_ambiguous_consensus_ch = Channel.empty()
        irma_qc_tsv_ch = Channel.empty()
        irma_qc_json_ch = Channel.empty()
        irma_coverage_tables_ch = Channel.empty()
        irma_padded_consensus_ch = Channel.empty()

        // align reads to reference genome
        if(params.pathogen == "flu") {
            irma_settings = Channel
                .fromPath(params.irma_settings)
                .map{file -> file}  

            reads
            .combine(irma_settings)
            .set{irma_input}

            if(params.platform == "nanopore"){
                    irma(irma_input, 
                        "FLU-minion",
                        extra_params.irma)
            } else {
                    irma(irma_input, 
                        "FLU",
                        extra_params.irma)
            }

            reference_genome = irma.out.reference  // Keep tuple(prefix, reference)
	    
            //process IRMA fasta output > followed by cat to merge the fasta files

            //get the segment type from the bam names
            flu_segment_typer(irma.out.bam)

            //Add the segment type to the fasta file
            irma.out.fasta.join(flu_segment_typer.out)
                .map {prefix, fasta, segment  -> tuple(prefix, fasta, segment)}
                .set{fasta_segment}
            
            //Merge the fasta files and change the headers
            process_irma_fasta(flu_segment_typer.out.map { prefix, segment -> tuple(prefix, segment.trim()) },//So that a whitespace isnt causing problems
                                    params.platform,
                                    params.sample_name,
                                    "amended_consensus",
                                    irma.out.fasta)

            // ── IRMA QC — per-segment quality evaluation ─────────────────────
            // Uses irma.out.fasta (individual per-segment FASTAs e.g. A_HA_H1.fasta,
            // A_PB2.fasta) joined with coverage tables from irma.out.tables and
            // version from irma.out.version.
            // Per-segment FASTAs are used — NOT the merged amended_consensus.fasta —
            // so each FASTA stem matches its coverage table stem directly:
            //   A_PB2.fasta <-> A_PB2-coverage.txt
            // No files are removed — advisory QC only. Users should review
            // the QC TSV/JSON before interpreting results for any flagged segment.
            irma.out.fasta
                .join(irma.out.tables.map { prefix, tables, fasta, version -> tuple(prefix, tables) })
                .join(irma.out.version)
                .map { prefix, fastas, tables, version -> tuple(prefix, fastas, tables, version) }
                .set { irma_qc_input }

            irma_qc(
                irma_qc_input,
                params.irma_min_avg_coverage,
                params.irma_min_consensus_length,
                params.irma_max_edge_ns,
                params.irma_deletion_hotspot_frac,
                params.irma_deletion_hotspot_window
            )
            // ─────────────────────────────────────────────────────────────────

            //Rename the files to the new naming structure
            rename_files(irma.out.folder,
                        flu_segment_typer.out.map { prefix, segment -> tuple(prefix, segment.trim()) },//So that a whitespace isnt causing problems
                        params.platform
                        )

            //Process to get ambigous bases and consensus
            rename_files.out.vcf
                .flatMap { prefix, files ->
                    files.collect { file -> [prefix,  file] }
                }
                .branch {
                    vcf: true  // All VCFs go into this channel
                }
                .set { split_vcfs }

            // IRMA VCFs can contain malformed INFO tags (e.g. PUB=x,y;,z) that
            // cause bcftools merge to drop later variants on the same contig.
            // Sanitize before tabix/merge so IRMA mixed SNPs reach consensus -I.
            sanitize_irma_vcf(split_vcfs.vcf)
                
            // You can now use the sanitized VCF channel in subsequent processes
            tabix(sanitize_irma_vcf.out.vcf, 
                        extra_params.samtools_tabix)
            bcftools_index(tabix.out.indexed.map {prefix, vcf, index  -> tuple(prefix, vcf)}, 
                            extra_params.bcftools_index)

            all_vcfs = bcftools_index.out.indexed
            all_vcfs
                .groupTuple()
                .set{all_vcfs_grouped}
                                
            //Merge the vcf files              
            bcftools_merge(all_vcfs_grouped, 
                            extra_params.bcftools_merge)                
            
	    // Remove variants with missing AQ (quality) values
	    remove_missing_aq(bcftools_merge.out.merged_vcf)

	    // Use filtered VCF for consensus
	    remove_missing_aq.out.filtered
		.join(reference_genome)  // Join by prefix (first element)
		.set { consensus_input } // consensus_input is now: tuple(prefix, vcf, index, reference)
	    
	    //Ambigous consensus
            bcftools_consensus_irma(consensus_input,
				    extra_params.bcftools_consensus_irma,
                                    params.bcftools_irma_consensus_filter_flu)
                                     
            bcftools_consensus_irma.out.consensus
		.join(process_irma_fasta.out.amended_consensus)
		.map { prefix, ambig_fasta, amended_fasta ->
			// Extract segment from amended consensus filename
			// e.g., "Infl_Infl_NAI02G-2025_nanopore_H1N1_amended_consensus.fasta" -> "H1N1"
			def filename = amended_fasta.getName()
			def parts = filename.split('_')
			def segment = parts[-3]  // Gets "H1N1" (second-to-last part before "amended")
        
			tuple(prefix, segment, ambig_fasta)
		}
		.set { bcf_fasta_input }

	    process_bcf_fasta(
		    bcf_fasta_input.map { prefix, segment, fasta -> tuple(prefix, segment) },
                    params.platform,
                    params.sample_name,
                    "ambigous_consensus",
                    bcf_fasta_input.map { prefix, segment, fasta -> tuple(prefix, fasta) })

            bcf_results(bcftools_consensus_irma.out.for_json)

            //prep tables for cleanup / jsonification
            rename_files.out.tables                    
                .join(process_irma_fasta.out.amended_consensus)
                .join(irma.out.version)
                .set{tables_in}

            //Tables2json for IRMA specific tables
            process_irma_tables2json(tables_in)

            //prep vcf for cleanup / jsonification
            rename_files.out.vcf                    
                .join(irma.out.version)
                .set{vcf_in}

            //Vcf2json for IRMA specific vcf / jsonification
            process_irma_vcf2json(vcf_in)

            //Merge the json files (irma_qc merged later in wgs after coverage masking)
            bcf_results.out.json
                    .join(process_irma_vcf2json.out.json)
                    .join(process_irma_tables2json.out.json)
                    .set{json}
            
            bam = irma.out.bam                
            merge_and_index(rename_files.out.bam,
                    extra_params.samtools_merge,
                    extra_params.samtools_index)
            trimmed_reads = merge_and_index.out.merged.map {prefix, bam, bai -> tuple(prefix, bam) }

            irma_reference_ch = irma.out.reference
            irma_ambiguous_consensus_ch = bcftools_consensus_irma.out.consensus
            irma_qc_tsv_ch = irma_qc.out.tsv
            irma_qc_json_ch = irma_qc.out.json
            irma_coverage_tables_ch = irma.out.tables
                .map { p, tables, amended, version -> tuple(p, tables) }
            irma_padded_consensus_ch = irma.out.padded_consensus

        } else {
            if(platform == "nanopore") {
                // reference genome comes as a tuple, only file is needed
                // for the next steps
                reference_genome
                    .map {prefix, reference -> reference}
                    .set{reference_ch}

                reads
                    .combine(reference_ch)
                    .set{minimap_align_input}
                // minimap
                minimap2(minimap_align_input, extra_params.minimap2)
                minimap2_out = minimap2.out.aln

                // conver to bam
                view(minimap2_out
                    .combine(Channel.from("BAM"))
                    .combine(reference_ch),
                    extra_params.samtools_view
                )
                align_out = view.out.all

                // trimming of primers
                sort_and_index(align_out, extra_params.samtools_sort, extra_params.samtools_index)
                ampliconclip(sort_and_index.out.aln_idx.combine(primers), extra_params.samtools_ampliconclip)
                trimmed_reads = ampliconclip.out.bam
                bam = trimmed_reads
                // gather json
                minimap2json(minimap2.out.for_json, "minimap2")
                json =  minimap2json.out.json
            } else {
                bwa_index(reference_genome, extra_params.bwa_index)
                reads
                    .combine(bwa_index.out.index)
                    .set{bwa_align_input}
                bwa_align(bwa_align_input, extra_params.bwa_align)
                align_out = bwa_align.out.sam

                // trimming of primers
                sort_and_index(align_out, extra_params.samtools_sort, extra_params.samtools_index)
                trim(sort_and_index.out.aln_idx.combine(primers), quality, extra_params.ivar_trim)
                trimmed_reads = trim.out.bam
                bam = trimmed_reads
                // gather json
                bwa2json(bwa_align.out.for_json, "bwa")
                json = bwa2json.out.json
            }
        }

    emit:
        bam 
        trimmed_reads
        json
        irma_reference = irma_reference_ch
        irma_ambiguous_consensus = irma_ambiguous_consensus_ch
        irma_qc_tsv = irma_qc_tsv_ch
        irma_qc_json = irma_qc_json_ch
        irma_coverage_tables = irma_coverage_tables_ch
        irma_padded_consensus = irma_padded_consensus_ch
}
