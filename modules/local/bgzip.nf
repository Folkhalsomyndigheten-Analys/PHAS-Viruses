/* gzip compress:  zip the  file 
homepage: 
    https://www.gnu.org/software/gzip/

input:
    tuple: prefix, file: file to compress
    val: compress or decompress
    str: extra parameters
output:
    tuple: sample name, path to compressed file
*/
process bgzip {
    container "quay.io/biocontainers/samtools:1.16.1--h6899075_1"
    input:
        tuple val(prefix), path(file)
        val(compress)
    output:
        tuple val(prefix), path("${file}.gz"), emit: consensus
        tuple val(prefix), path("${prefix}_bgzip.json"), path("version.txt"), emit: for_json
        
    script:
       if ("${compress}" == "compress") { 
            mode = " -c "
        } else if ("${compress}" == "decompress"){
            mode = " -d "
        }
        """
        bgzip ${mode} ${file} > ${file}.gz
        
        bgzip --version | head -n 1 > version.txt

        # no output, write an empty json
        touch "${prefix}_bgzip.json"
        """

}