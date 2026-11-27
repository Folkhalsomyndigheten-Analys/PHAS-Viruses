/* dispatch_inputs: return reads Channels from paths/manifests

input:
    path: path to reads or to manifest
    str: either of 'illumina', 'ion', 'nanopore', 'hybrid_single', 'hybriud_paired'
    bool: fastq files splitted
    str: workflow type, either of 'standard', 'amplicon'
    str: path to consensus input
output:
    tuple: id, short reads
    tuple: id, long reads
    tuple: id, consensus
    tuple: id, coverage
*/
include {concatenate} from "../modules/local/concatenate.nf"

workflow dispatch_inputs {
    take:
        input
        platform
        split_fastq
        workflow_type
        consensus_input
    main:
        coverage = ""
        consensus = ""

        if (input ==~ /.*csv/) {
            if (platform !in ["illumina", "ion", "nanopore", "hybrid_single", "hybrid_paired"]) {
                log.error("--platform not one of ['illumina', 'ion', 'nanopore', 'hybrid_single', 'hybrid_paired']. Exiting")
                System.exit(1)
            } else {
                // Ion amplicon
                if (workflow_type in ["amplicon"] && platform !in ["ion"]) {
                    log.error("--platform not one of ['ion'] for Amplicon. Exiting")
                    System.exit(1)
                } else {
                    consensus = Channel
                        .fromPath(input)
                        .splitCsv(header: true)
                        .map{get_consensus(it)}
                    coverage = Channel
                        .fromPath(input)
                        .splitCsv(header: true)
                        .map{get_coverage(it)}
                    short_reads = ""
                    long_reads = ""      
                }

                // nanopores with splitted fasta files
                if(split_fastq && platform == "nanopore") {
                    short_reads = ""
                    csv_reads = Channel
                        .fromPath(input)
                        .splitCsv(header: true)
                        .map{ row-> tuple(row.id, file(row.split_reads + "/*.fastq.gz"))}
                    concatenate(csv_reads)
                    long_reads = concatenate.out.fastq

                } else {
                    short_reads = Channel
                        .fromPath(input)
                        .splitCsv(header: true)
                        .map{get_short_reads(it)}
                    long_reads = Channel
                        .fromPath(input)
                        .splitCsv(header: true)
                        .map{get_long_reads(it)}

                }
            }
        // Reads from path are disabled at the moment
        // } else if (input ==~ /.*fastq/ | input ==~ /.*fastq.gz/ | input ==~ /.*fq.gz/ | input ==~ /.*bam/) {
        //     // reads to channels
        //     if (platform == "illumina") {
        //         short_reads = Channel
        //             .fromFilePairs(input)
        //         long_reads = ""
        //     } else if (platform == "ion") {
        //         short_reads = Channel
        //             .fromPath(input)
        //             .map{ file -> tuple(file.simpleName, file)}
        //         long_reads = ""
        //     } else if (platform == "nanopore") {
        //         short_reads = ""
        //         long_reads = Channel
        //             .fromPath(input)
        //             .map{ file -> tuple(file.simpleName, file)}
        //     } else if (platform == /hybrid.*/) {
        //         log.error("--platform hybrid_* are not supported when providing file paths. Please provide a manifest file")
        //         System.exit(1)
        //     } else {
        //         log.error("--platform not one of ['illumina', 'ion', 'nanopore']. Exiting")
        //         System.exit(1)
        //     }
        } else {
            log.error("Something went wrong during input parsing. Please provide files with the supported file extensions")
            System.exit(1)
        }
    emit:
        short_reads  // tuple val(id), reads, may be paired-end; or None
        long_reads   // tuple val(id), reads; or None
        consensus    // tuple val(id), reads, consensus; or None
        coverage     // tuple val(id), reads, coverage; or None
}

// functions for manifest input handling
def get_short_reads(LinkedHashMap row) {
    def short_reads = []
    if (!row.id) {
        log.error("manifest must contain an id column. Exiting")
        System.exit(1)
    } else {
        if (row.reads) {
            short_reads = [row.id, file(row.reads)]
        } else if (row.forward && row.reverse) {
            short_reads = [row.id, [file(row.forward), file(row.reverse)]]
            log.info(short_reads)
        } else {
            short_reads = ""
        }
    }
    return short_reads
}

def get_long_reads(LinkedHashMap row) {
    def long_reads = []
    if (!row.id) {
        log.error("manifest must contain an id column. Exiting")
        System.exit(1)
    } else {
        if (row.long_reads) {
            long_reads = [row.id, file(row.long_reads)]
        } else {
            long_reads = ""
        }
    }
    return long_reads
}

def get_consensus(LinkedHashMap row) {
    def consensus = []
    if (!row.id) {
        log.error("manifest must contain an id column. Exiting")
        System.exit(1)
    } else {
        if (row.consensus) {
            consensus = [row.id, file(row.consensus)]
        } else {
            consensus = ""
        }
    }
    return consensus
}

def get_coverage(LinkedHashMap row) {
    def coverage = []
    if (!row.id) {
        log.error("manifest must contain an id column. Exiting")
        System.exit(1)
    } else {
        if (row.coverage) {
            coverage = [row.id, file(row.coverage)]
        } else {
            coverage = ""
        }
    }
    return coverage
}