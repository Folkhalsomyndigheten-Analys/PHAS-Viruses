/* read_qc: QC of reads with optional host filtering (Hostile)

input:
    tuple: sample name, path to reads (.fastq.gz)
    str: either of 'illumina', 'ion' or 'nanopore'
    path: path to hostile index directory (optional; skip host filtering if empty)
    str: extra parameters
output:
    path: path to fastqc output (html report and zip files containing the QC 
    information)
    tuple: sample name, path to qc json file
    tuple: sample name, path to QC:ed and filtered reads (SE or PE)
    tuple: sample name, path to json file with all results
*/
include {fastqc} from "../modules/fastqc.nf"
include {fastp} from "../modules/fastp.nf"
include {fastplong} from "../modules/fastplong.nf"
include {hostile} from "../modules/hostile.nf"
include {rasusa_coverage} from "../modules/rasusa.nf"
include {results2json as fastqc2json; results2json as hostile2json; results2json as rasusa2json} from "../modules/results2json.nf"
include {hostile_parser} from "../modules/local/result_extractor.nf"

workflow read_qc {
    take:
        reads
        platform
        hostile_db
        extra_params
    main:
        // preprocessing
        if(platform == "ion") {
            qc = fastqc(reads, extra_params.fastqc)
            fastp(reads, true, 20, 20, 50, extra_params.fastp)
            trimmed_reads = fastp.out.reads
            single_end = true
            aligner = "bowtie2"
        } else if (platform == "illumina") {
            qc = fastqc(reads, extra_params.fastqc)
            fastp(reads, false, 30, 30, 50, extra_params.fastp)
            trimmed_reads = fastp.out.reads
            single_end = false
            aligner = "auto"
        } else if (platform == "nanopore") {
            qc = fastqc(reads, extra_params.fastqc)
            fastplong(reads, 5, 5, 100, extra_params.fastplong)
            trimmed_reads = fastplong.out.reads
            single_end = true
            aligner = "auto"
        }

	// Create a simple process to make a dummy JSON for fastqc
	process create_fastqc_stub {
	    input:
	        tuple val(prefix), path(fastqc_files), path(version)
	    output:
	        tuple val(prefix), path("${prefix}_fastqc_stub.json"), path(version)
	    script:
	        """
	        echo '{}' > ${prefix}_fastqc_stub.json
	        """
	}

	// Call it before fastqc2json
	create_fastqc_stub(qc.for_json)

	// Now pass the stub JSON to results2json (aliased as fastqc2json)
	fastqc2json(create_fastqc_stub.out, 'fastqc')

	for_json = fastqc2json.out.json        
        
        // host filtering (optional — skipped when --hostile_db is unset)
        if(hostile_db) {
            hostile(
                trimmed_reads,
                single_end,
                file(hostile_db),
                aligner,
                extra_params.hostile
            )
            hostile2json(hostile.out.for_json, "hostile")
            hostile_parser(hostile2json.out.json)
            for_json = for_json.join(hostile_parser.out.json)
            reads_after_host = hostile.out.reads
        } else {
            log.warn "--hostile_db not provided. Skipping host filtering"
            reads_after_host = trimmed_reads
        }

        // Subsampling (coverage-based)
        if(params.subsampling > 0) {
            // Determine genome size and target coverage based on pathogen
            if(params.pathogen == "flu") {
                // For flu: use conservative approach with 1.5x safety factor
                genome_size = 13600
                target_coverage = params.subsampling * 1.5
                log.info "Subsampling flu to ${target_coverage}x coverage (${params.subsampling}x × 1.5 safety factor)"
            } else if(params.pathogen == "sars_cov_2") {
                genome_size = 30000
                target_coverage = params.subsampling
                log.info "Subsampling SARS-CoV-2 to ${target_coverage}x coverage"
            } else {
                // Default genome size
                genome_size = 30000
                target_coverage = params.subsampling
                log.warn "Using default genome size (30kb) for subsampling"
            }
            
            rasusa_coverage(
                reads_after_host,
                genome_size,
                target_coverage,
                extra_params.rasusa
            )
            reads_for_assembly = rasusa_coverage.out.reads  // Note: using .reads, not .fastq
            rasusa2json(rasusa_coverage.out.for_json, "rasusa")
            for_json = for_json.join(rasusa2json.out.json)
        } else {
            reads_for_assembly = reads_after_host
        }

    emit:
        qc_results = qc.all
        qc_json = qc.for_json
        filtered_reads = reads_for_assembly  // This is what wgs.nf uses!
        json = for_json
}
