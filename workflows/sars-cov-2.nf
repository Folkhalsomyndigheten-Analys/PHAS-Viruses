/* sars-cov-2: Processes SARS-CoV-2 samples

input:
    path: path to reads
    path: path to reference genome
    str: extra parameters

output:
    tuple: sample name, nextclade results
    tuple: sample name, pangolin results
    tuple: sample name, results in json format
    tuple: sample name, primary results
    tuple: sample name, secondary results
*/
include {nextclade_wf} from "./nextclade.nf"
include {pangolin} from "../modules/pangolin.nf"
include {results2json as pangolin2json} from "../modules/results2json.nf"
include {sars_cov_2_results as primary_results; sars_cov_2_results as secondary_results;nextclade_parser} from "../modules/local/result_extractor.nf"

workflow sars_cov_2_wf {
    take: 
        input
        reference
        extra_params
    main:
        // Load Nextclade DB
        nextclade_db = Channel.value(file(params.nextclade_db))
            .map(file -> tuple(file.simpleName, file))

        nextclade_wf(
            input, 
            file(params.primers), // cant be a channel, need a file to check the file extension
            reference,
            params.pathogen,
            extra_params
        )
        //TSV, JSON and ALL are not used? remove them?
        // Nextclade uses a specific parser to unnest relevant columns
        nextclade_parser(nextclade_wf.out.raw_for_json)

        // pangolin
        pangolin(
            input, 
            params.pangolin_mode,
            params.skip_scorpio,
            extra_params.pangolin
        )
        pangolin2json(pangolin.out.for_json, "pangolin")
        primary_results(nextclade_wf.out.for_json, "primary")
        secondary_results(nextclade_wf.out.for_json, "secondary")
    emit:
        nextclade_ch = nextclade_wf.out.json
        pangolin_ch = pangolin.out.csv
        json = nextclade_parser.out.json
            .join(pangolin2json.out.json)
        primary_result = primary_results.out
        secondary_result = secondary_results.out
}
