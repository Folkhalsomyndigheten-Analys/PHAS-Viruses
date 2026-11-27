/* consensus: create consensus sequence

input:
    tuple: sample name, path to reads
    str: platform (either 'illumina', 'ion', or 'nanopore')
    tuple: reference name, path to reference genome (.fasta)
    int: minimum variant quality
    int: minimum read depth
    str: extra parameters
output:
    tuple: sample name, consensus (.fa)
    tuple: sample name, path to alignment index (.bam.bai)
    tuple: sample name, path to coverage file (.txt)
    json: sample name, json file with all results
*/
include {sort_and_index; depth; mpileup; faidx; tabix as tabix1; tabix as tabix2;tabix as tabix3} from "../modules/samtools.nf"
include {consensus} from "../modules/ivar.nf"
include {medaka_consensus; medaka_consensus_to_vcf; medaka_annot} from "../modules/medaka.nf"
include {filter_variants; bcftools_consensus} from "../modules/bcftools.nf"
include {depth_to_bed} from "../modules/local/depth_to_bed.nf"
include {
    results2json as samtools2json; 
    results2json as ivar2json; 
    results2json as medaka2json; 
    results2json as bcftools2json
    } from "../modules/results2json.nf"

workflow consensus_wf {
    take:
        reads
        platform
        reference_genome
        min_variant_quality
        min_read_depth
        extra_params
    main:
        sort_and_index(reads, extra_params.samtools_sort, extra_params.samtools_index)
        
        // Samtools don't produce outputs for json yet,
        // We only run once the results2json to get the version
        samtools2json(sort_and_index.out.for_json, "samtools")

        // calculate the coverage
        depth(sort_and_index.out.aln_idx, extra_params.samtools_depth)

        if (platform ==~ /nanopore/) {
            // Index reference per sample (prefix matches reads for flu; broadcast for SARS/RSV)
            faidx(reference_genome, extra_params.samtools_faidx)

            // create consensus hdf
            // medaka 2.2.1 biocontainer bundles only v5.x models; other models
            // are downloaded to $HOME/.medaka/data (see medaka.nf beforeScript).
            // Use r1041_e82_400bps_hac_v5.2.0 to avoid per-sample downloads.
            sort_and_index.out.aln_idx
                .combine(Channel.from("r1041_e82_400bps_hac_v5.2.0"))
                .set {medaka_input}

            medaka_consensus(medaka_input, extra_params.medaka_consensus)

            // create the vcf — join by sample prefix (combine would cross-match flu references)
            medaka_consensus.out.assembly
                .join(reference_genome)
                .set{medaka_vcf_input}
            medaka_consensus_to_vcf(medaka_vcf_input, extra_params.medaka_consensus_to_vcf)
           
            // annotate the vcf
            medaka_consensus_to_vcf.out.consensus
                .join(reference_genome)
                .join(sort_and_index.out.aln_idx)
                .set{vcf_for_annotation}
            medaka_annot(vcf_for_annotation, extra_params.medaka_annot)
            //index annotated vcf
            tabix1(medaka_annot.out.vcf, extra_params.samtools_tabix)
            tabix1.out.indexed
                .set{vcf_to_filter}
            
            // filter by quality and read depth
            filter_variants(vcf_to_filter, min_variant_quality, min_read_depth, extra_params.bcftools_filter_variants)

            // compress and index pass VCF
            tabix2(filter_variants.out.pass, extra_params.samtools_tabix)
            tabix2.out.indexed 
                .set{pass_vcf}

            // compress and index failed VCF
            tabix3(filter_variants.out.failed, extra_params.samtools_tabix)
            tabix3.out.indexed 
                .set{failed_vcf}

            // identify low coverage regions
            depth_to_bed(depth.out.coverage, min_read_depth)

            // create consensus with bcftools and apply a mask
            bcftools_consensus(pass_vcf
                .join(failed_vcf)
                .join(depth_to_bed.out.low_cov_regions)
                .join(reference_genome),
                extra_params.bcftools_consensus
            )
            consensus_sequence = bcftools_consensus.out.consensus

            bcftools2json(filter_variants.out.for_json, "bcftools")
            medaka2json(medaka_consensus.out.for_json, "medaka")
            consensus_json = bcftools2json.out.json
                .join(medaka2json.out.json)
            //add consensus_report
        } else {      

            sort_and_index.out.aln_idx
                .combine(reference_genome)
                .set{mpileup_input}
            mpileup(
                mpileup_input,
                true,
                extra_params.samtools_mpileup
            )
            consensus(mpileup.out.txt, extra_params.ivar_consensus)
            consensus_sequence = consensus.out.consensus

            ivar2json(consensus.out.for_json, "ivar")
            consensus_json = ivar2json.out.json
            //add consensus_report
        }
    emit:
        // TODO decide if we need mpileout and consensus_report
        //mpileup = mpileup.out
        //consensus_report = consensus.out.report
        consensus_sequence
        aln_idx = sort_and_index.out.aln_idx
        coverage = depth.out.coverage
        json = samtools2json.out.json
            .join(consensus_json)
}
