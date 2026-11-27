/* fastp: a ultra-fast FASTQ preprocessor 
homepage: https://github.com/OpenGene/fastp

input:
    tuple: sample name, list of reads in fastq(.gz) format
    bool: is the input single end reads or not
    int: mean quality for the trimming sliding window
    int: mean quality threshold for individual bases
    int: minimum length for keeping a sequence
    str: extra parameters
output:
    tuple: sample name, list of reads in fastq.gz format
    tuple: sample name, file for json, version file
*/
process fastp {
    container "quay.io/biocontainers/fastp:0.23.2--h79da9fb_0"
    input:
        tuple val(prefix), path(reads)
        val(single_end)
        val(trim)
        val(filter)
        val(len)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_trimmed*.fastq.gz"), emit: reads
        tuple val(prefix), path("${prefix}_fastp.json"), path("version.txt"), emit: for_json
      
    script:
        def pe_input = single_end ? '' :  "-I \"${reads[1]}\""
        def pe_output1 = single_end ? "-o \"${prefix}_trimmed.fastq.gz\"" :  "-o \"${prefix}_trimmed_R1.fastq.gz\""
        def pe_output2 = single_end ? '' :  "-O \"${prefix}_trimmed_R2.fastq.gz\""
        """
        fastp ${extra_params} -w "${task.cpus}" -q "${filter}" -l "${len}" -M "${trim}" \
            -i "${reads[0]}" $pe_input $pe_output1 $pe_output2
        mv fastp.json "${prefix}_fastp.json"
        fastp --version 2>&1 | tee  version.txt
        """
}

