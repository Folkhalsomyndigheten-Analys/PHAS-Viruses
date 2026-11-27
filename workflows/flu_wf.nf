/* flu: Processes flu samples. Note no pangolin in the pipeline!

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
include {flu_segment_typer} from "../modules/local/result_extractor.nf"
include {bam_to_fasta as samtools_bam_to_fasta} from "../modules/samtools.nf"
include {primary_results_flu as primary_results; 
        secondary_results_flu as secondary_results;
        nextclade_parser} from "../modules/local/result_extractor.nf"

process cleanup_nextclade_flu {
    input:
        val(ready)  // Just a signal that everything is done
    
    script:
        """
        rm -rf ${params.output}/nextclade
        echo "Cleaned up nextclade output folder"
        """
}

workflow flu_wf {
    take: 
        input
        reference
        bam
        extra_params
    main:
        // Load Nextclade DB


        bam
        .flatMap { prefix, bam_files -> bam_files.collect { bam -> tuple(prefix, bam) } }
        .set{bam_split}
        // bamsplit -> samtools_fasta -> nextclade_wf -> collect_results

        // Convert bam to fasta
        samtools_bam_to_fasta(
            bam_split, 
            extra_params.samtools_bam_to_fasta)

        fasta_split = samtools_bam_to_fasta.out.fasta


        // Nextclade
        nextclade_wf(
            fasta_split,  
            params.primers, // cant be a channel, need a file to check the file extension
            reference,
            params.pathogen,     
            extra_params
        )

        primary_results(bam)
        secondary_results(nextclade_wf.out.for_json)
        

        // Cleanup after all results are ready
        secondary_results.out
            .map { prefix, result -> "cleanup_ready" }
            .first()
            .set { cleanup_signal }
            
        cleanup_nextclade_flu(cleanup_signal)

    emit:
        //nextclade_ch = nextclade_wf.out.json
        json = nextclade_wf.out.for_json           
        primary_result =primary_results.out 
        secondary_result = secondary_results.out
}
