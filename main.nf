#!/usr/bin/env nextflow
nextflow.enable.dsl=2

// Import processes
include {result_json; clean_json} from "./modules/result_json.nf"
include {report} from "./modules/local/report.nf"
include {save_consensus; save_coverage} from "./modules/local/save_files.nf"
include {normalize_consensus_header} from "./modules/local/normalize_consensus_header.nf"
include {fastqc2json; results2json as cov2json} from "./modules/results2json.nf"
include {process_extra} from "./modules/local/result_extractor.nf"
include {rename_results; rename_reports} from "./modules/local/rename_files.nf"  

// import workflows
include {dispatch_inputs} from "./workflows/sanitise_inputs.nf"
include {sars_cov_2_wf} from "./workflows/sars-cov-2.nf"
include {flu_wf} from "./workflows/flu_wf.nf"
include {nk_wf} from "./workflows/nk_wf.nf"

include {wgs_wf} from "./workflows/wgs.nf"

workflow {
    println "Starting PHAS-Viruses workflow"
    if(params.sample_name) {
        println "sample name: ${params.sample_name}"
    }
    // Define input parameters
    // Add empty file for empty channels
    empty_file = "${workflow.projectDir}/assets/empty_file.txt"

    // Create output folder if not specified
    if(!params.output) {
        def file = new File("./results")
        file.mkdir()
        log.warn("No output path provided, results will be written to ./results")
    }
    // input channels
    if (params.input) {
        input_to_dispatch = params.input
    } else {
        log.error("Please provide --input with a path to reads or a csv file. Exiting")
        System.exit(1)
    }

    dispatch_inputs(input_to_dispatch, params.platform, params.split_fastq, params.workflow_type, params.consensus_input)

    // ========== NK DETECTION AND ROUTING - MUST HAPPEN BEFORE ANY WORKFLOW ==========
    
    // Determine which channel to use based on platform
    if (params.platform ==~ /hybrid.*/ ) {
        log.error("Hybrid data is currently unsupported in PHAS-Viruses")
        System.exit(1)
        
    } else if (params.platform ==~ /ion/ & params.workflow_type ==~ /amplicon/) {
        save_consensus(dispatch_inputs.out.consensus)
        normalize_consensus_header(save_consensus.out.consensus)
        input_for_branching = normalize_consensus_header.out.consensus

    } else if (params.platform ==~ /illumina/ | params.platform ==~ /ion/) {
        input_for_branching = dispatch_inputs.out.short_reads
        
    } else if (params.platform ==~ /nanopore/) {
        input_for_branching = dispatch_inputs.out.long_reads
    }
    
    // ========== BRANCH NK vs NORMAL SAMPLES ==========
    // nk_sample: explicit NK run (e.g. manifest id no longer contains _NK_). Name-based rule kept for backward compatibility.
    if (params.nk_sample) {
        log.info("params.nk_sample=true: all samples are routed to the NK workflow (per-row id pattern ignored for NK vs normal split).")
    }
    input_for_branching
        .branch { prefix, reads ->
            nk: params.nk_sample || prefix.matches(/.*[_-]NK[ABC]?[_-].*/)
            normal: true
        }
        .set { sample_branches }
    
    // From now on, use ONLY the branched channels
    input_nk = sample_branches.nk
    input = sample_branches.normal  // This is what goes to normal workflow
    
    // Count samples for logging
    input_nk.count().view { nk_count -> "🧪 NK samples detected: ${nk_count}" }
    input.count().view { normal_count -> "✅ Normal samples: ${normal_count}" }

    // ========== RUN NK WORKFLOW (BEFORE WGS_WF) ==========
    if(params.workflow_type == "wgs") {
        // Fetch reference genome for NK workflow
        if(!params.reference_genome) {
            log.error("--reference_genome not provided")
            System.exit(1)
        }
        
        reference_for_nk = Channel
            .fromPath(params.reference_genome)
            .map{file -> tuple(file.simpleName, file)}
        
        primers_for_nk = params.primers ? Channel.fromPath(params.primers) : Channel.from("")
        
        // Run NK workflow ONLY on NK samples
        nk_wf(
            input_nk,
            params.platform,
            params.pathogen,
            reference_for_nk,
            primers_for_nk,
            params.extra
        )
        // NK samples are DONE - they save directly to outputs/nk_controls/
    }

    // ========== CONTINUE WITH NORMAL SAMPLES ONLY ==========
    // From this point forward, 'input' contains ONLY normal samples (NK filtered out)
    
    // Start empty channels and fill when necessary.
    primary_result = input.map{ list -> tuple(list[0], "")}
    secondary_result = input.map{ list -> tuple(list[0], "")}
    sqs = input.map{ list -> tuple(list[0], 0)}
    lqs = input.map{ list -> tuple(list[0], 0)}
    qc = input.map{ list -> tuple(list[0], file(empty_file))}
    extra_ch = input.map{ list -> tuple(list[0], file(empty_file))}

    // Create for_json channel, add jsons as needed
    input
        .map{ tuple -> tuple[0]}
        .set { for_json }

//--------------------------------- Run the workflows ---------------------------------//

    if (params.workflow_type == "wgs") {
        wgs_wf(input, params.extra)
        if (params.pathogen == "flu") {
            input = wgs_wf.out.consensus
        } else {
            normalize_consensus_header(wgs_wf.out.consensus)
            input = normalize_consensus_header.out.consensus
        }
        for_json = for_json.join(wgs_wf.out.json)
        sqs = wgs_wf.out.sqs
        lqs = wgs_wf.out.lqs
        bam = wgs_wf.out.bam
        coverage = wgs_wf.out.coverage
        fastqc2json(wgs_wf.out.qc_json, "fastqc")
        qc = fastqc2json.out.json
    } else if (params.workflow_type == "amplicon") {
        save_coverage(dispatch_inputs.out.coverage)
        coverage = save_coverage.out.coverage
    }


    // convert coverage to json, adding an empty version file
    cov2json(coverage.map{tup -> tuple(tup[0], tup[1], empty_file)}, "coverage")

    // Consensus is available, run pathogen specific workflows

    // SARS-CoV-2
    if(params.pathogen == "SARS-CoV-2" ) {
        // Fetch the reference genome
        if(!params.reference_genome) {
            log.error("--reference_genome not provided")
            System.exit(1)
        } else {
            reference = Channel
                .fromPath(params.reference_genome)
                .map{file -> tuple(file.simpleName, file)}
        }

        sars_cov_2_wf(input, reference, params.extra)
        for_json = for_json.join(sars_cov_2_wf.out.json)
        primary_result = sars_cov_2_wf.out.primary_result
        secondary_result = sars_cov_2_wf.out.secondary_result
    }

    if(params.pathogen == "flu") {
    // Fetch the reference genome
        if(!params.reference_genome) {
            log.error("--reference_genome not provided")
            System.exit(1)
        } else {
            reference = Channel
                .fromPath(params.reference_genome)
                .map{file -> tuple(file.simpleName, file)}
        }

        flu_wf(input, reference, bam, params.extra)
        for_json = for_json.join(flu_wf.out.json)
        primary_result = flu_wf.out.primary_result
        secondary_result = flu_wf.out.secondary_result
    }

    // gather json results
    // map all the channels into a tuple with prefix and the json paths
    for_json
        .map{list -> tuple(list[0], list[1..-1])}
        .set{json_input}

    // Target needs to be a channel
    target_ch = for_json
        .map{list -> tuple(list[0], params.pathogen)}


    // Result summary in JSON format
    result_json(
        json_input
            .join(target_ch)
            .join(primary_result)
            .join(secondary_result)
            .join(sqs)
            .join(lqs)
            .join(qc),
        "${workflow.projectDir}/assets/core.json",
        params.sample_name,
        params.run_name,
        params.platform,
        workflow.manifest.name,
        workflow.manifest.version,
        )

    clean_json(result_json.out.json, "${workflow.projectDir}/assets/column_types.json")

    // Rename files based on profile
    rename_results(clean_json.out.json)

    json_input = rename_results.out.json

    // Generate the report
    if(params.primers.isEmpty()) {
        primers = ("${workflow.projectDir}/data/primers_empty.bed")
    } else {
        primers = params.primers
    }

    report(
        file("${workflow.projectDir}/assets/virus_report_flu.Rmd"),
	file("${workflow.projectDir}/assets/virus_report_SARS-CoV-2.Rmd"),
        file("${workflow.projectDir}/assets/styles.css"),
        file("${workflow.projectDir}/assets/functions.R"),
        workflow.manifest.version,
        json_input
            .join(coverage)
            .join(qc),
        file(params.reference_genome),
        reference_annotation_file = params.pathogen == "SARS-CoV-2" ?
            (params.reference_annotation ?
                file(params.reference_annotation) :
                { log.error("--reference_annotation required for SARS-CoV-2"); System.exit(1) }()
            ) :
            file("${workflow.workDir}/empty_genome_annotation.txt").tap { it.text = '' },
        params.pathogen,
        params.workflow_type,
        file(primers)
    )

    // Rename HTML reports based on profile
    rename_reports(report.out.report)
}
