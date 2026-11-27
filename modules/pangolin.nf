/* pangolin: phylogenetic assignment of named global outbreak lineages
homepage: https://cov-lineages.org/resources/pangolin.html

input:
    tuple: sample name, path to file (.fasta)
    string: analysis mode (either of accurate, fast, pangolearn, or usher)
    str: extra parameters
output:
    tuple: sample name, path to results file (.csv)
    tuple: sample name, file for json, version file
*/
/* TODO: container version should be changed to latest eventually when pulling 
from a local repository */
process pangolin {
    container "docker.io/staphb/pangolin:4.4-pdata-1.41"
    input:
        tuple val(prefix), path(consensus)
        val(analysis_mode)
        val(skip_scorpio)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_pangolin.csv"), emit: csv
        tuple val(prefix), path("${prefix}_pangolin.csv"), path("version.txt"), emit: for_json
    script:
        def scorpio_args = skip_scorpio ? '--skip-scorpio' :  ''
        """
        pangolin ${extra_params} \
            -t ${task.cpus} \
            $scorpio_args \
            --outfile "${prefix}_pangolin.csv" \
            --analysis-mode ${analysis_mode} \
            "${consensus}"

        pangolin -v > version.txt
        pangolin -pv >> version.txt
        """
}

