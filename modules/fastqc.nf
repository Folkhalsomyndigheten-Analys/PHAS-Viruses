/* fastqc: a quality control tool for high throughput sequence data
homepage: http://www.bioinformatics.babraham.ac.uk/projects/fastqc/

input:
    tuple: sample name, list of reads in fastq(.gz) format
    str: extra parameters
output:
    path: html report and zip files containing the QC information
    tuple: sample name, file for json, version file
*/
process fastqc {
    container "quay.io/biocontainers/fastqc:0.12.1--hdfd78af_0"
    input:
        tuple val(prefix), path(reads)
        val(extra_params)
    output:
        tuple val(prefix), path("*_fastqc.{zip,html}"), emit: all
        tuple val(prefix), path("*_fastqc.zip"), path("version.txt"), emit: for_json
    script:
        """
        fastqc ${extra_params} -t "${task.cpus}" ${reads}
        fastqc -v > version.txt
        """
}
