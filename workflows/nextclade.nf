/* nextclade_wf: clade assignment, mutation calling, sequence quality checks
input:
    tuple: sample name, path to query sequence (.fasta)
    tuple: nextclade reference data set, path to folder with reference data
    path: path to file with primers (.csv or .bed)
    tuple: reference genome name, path to reference genome (.fasta)
    str: extra parameters
output:
    tuple: sample name, path to results
    tuple: sample name, path to results in tsv format
    tuple: sample name, path to results in nextclade json format
    tuple: sample name, path to results in json format 
*/
include {bedtocsv} from "../modules/bedtools.nf"
include {nextclade; nextclade_irma} from "../modules/nextclade.nf"
include {results2json as nextclade2json } from "../modules/results2json.nf"
include {merge_tsv; merge_json} from "../modules/local/merge_tsv.nf"
include {nextclade_parser_irma} from "../modules/local/result_extractor.nf"

workflow nextclade_wf {
    take:
        sequence
        primers
        reference_genome
        pathogen
        extra_params
    main:


        nextclade_reference = Channel.value(file(params.nextclade_db))
            .map(file -> tuple(file.simpleName, file))
            
        if(params.pathogen =="flu") {


        // match split fasta with its corresponding nextclade db
        sequence
            .combine(nextclade_reference)
            .set{nextclade_input}

        //Run nextclade on the IRMA data
        nextclade_irma(nextclade_input, extra_params.nextclade)
        json = nextclade_irma.out.json
        // collect all the jsons and tsvs for the results folder
        all = nextclade_irma.out.all
        nextclade_irma.out.all
            .groupTuple()
            .set{all_collect}
        
        nextclade_irma.out.json
            .groupTuple()
            .set{jsons_collect}
        
        nextclade_irma.out.tsv
            .groupTuple()
            .set{tsv_collect}

        //Primary results and secondary results stay the same (H1: 1, N3: 2 etc)         

        nextclade_irma.out.json
            .filter { prefix, file -> 
                file.name.contains('_ha_h') || file.name.contains('_na_n') 
            }
            .groupTuple()
            .set { jsons_ha_na }

        jsons_ha_na
	    .join(nextclade_irma.out.version)
	    .set{jsons_ha_na_with_version}

	nextclade_parser_irma(jsons_ha_na_with_version, pathogen)
	for_json = nextclade_parser_irma.out.json
	raw_for_json = Channel.empty()  // dummy, not used in flu path
        
        }else{

        if(primers.getExtension() == "bed") {
            bedtocsv(primers, reference_genome, extra_params.bedtools_bedtocsv)
            primers_csv = bedtocsv.out.csv
        } else {
            primers_csv = primers
        }
        sequence
            .combine(nextclade_reference)
            .combine(primers_csv)
            .set{nextclade_input}
        nextclade(nextclade_input, extra_params.nextclade)
        nextclade2json(nextclade.out.for_json, "nextclade")
        for_json = nextclade2json.out.json
        json = nextclade.out.json
	raw_for_json = nextclade.out.for_json // raw nextclade json + version, SARS only
/*
        all = nextclade.out.all
        tsv = nextclade.out.tsv
        
*/
        }


    emit:
    json
    for_json
    raw_for_json
    /*
        all
        tsv
        
        */
        for_json
}
