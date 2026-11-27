/* assembly_and_consensus: assemble and/or create consensus sequence

input:
    tuple: sample name, path to reads (.fastq.gz)
    str: platform (either of 'illumina', 'ion' or 'nanopore')
    str: extra parameters 
output:
    tuple: sample name, assembly (.fasta)
    tuple: sample name, file for json
*/
include {spades} from "../modules/spades.nf"
include {flye} from "../modules/flye.nf"
include {results2json as flye2json; results2json as spades2json} from "../modules/results2json.nf"

workflow assembly_wf {
    take:
        reads
        platform
        extra_params
    main: 
        // assembly
        if(platform == "nanopore") {
            flye(reads, extra_params.flye)
            out_assembly = flye.out.contigs
            flye2json(flye.out.for_json, "flye")
            json = flye2json.out.json
        } else {
            spades(reads, extra_params.spades)
            out_assembly = spades.out.assembly
            spades2json(spades.out.for_json, "spades")
            json = spades2json.out.json
        } 
    emit:
        out_assembly
        json
}
