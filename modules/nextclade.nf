/* nextclade: clade assignment, mutation calling and sequencing quality checks
homepage: https://clades.nextstrain.org/

input:
    tuple: sample name, path to query sequence (.fasta), reference name,
        path to folder with reference data (see
        https://docs.nextstrain.org/projects/nextclade/en/stable/user/input-files.html),
        path to file with primers (.csv)
output:
    tuple: sample name, path to results folder
    tuple: sample name, path to .json result file
    tuple: sample name, path to .tsv results file
*/
process nextclade {
    container "quay.io/biocontainers/nextclade:3.10.2--h9ee0642_0"
    input:
        tuple val(prefix), path(query), val(ref_prefix), path(reference), path(primers)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_nextclade/"), emit: all
        tuple val(prefix), path("${prefix}_nextclade/${prefix}_nextclade.json"), emit: json
        tuple val(prefix), path("${prefix}_nextclade/${prefix}_nextclade.tsv"), emit: tsv
        tuple val(prefix), path("${prefix}_nextclade/${prefix}_nextclade.json"), path("version.txt"), emit: for_json
    script:
        """
        nextclade run ${extra_params} \
            --output-all "${prefix}_nextclade/" \
            --jobs ${task.cpus} \
            --input-dataset ${reference} \
            --input-pcr-primers ${primers} \
            --output-basename "${prefix}" \
            --output-json "${prefix}_nextclade/${prefix}_nextclade.json" \
            --output-tsv "${prefix}_nextclade/${prefix}_nextclade.tsv" \
            --output-tree "${prefix}_nextclade/${prefix}_nextclade.auspice.json" \
            ${query} \

        nextclade --version > version.txt
        """
}


/* nextclade without needign a primer: clade assignment, mutation calling and sequencing quality checks
homepage: https://clades.nextstrain.org/

input:
    tuple: sample name, path to query sequence (.fasta), reference name,
        path to folder with reference data (see
        https://docs.nextstrain.org/projects/nextclade/en/stable/user/input-files.html),
        path to file with primers (.csv)
    str: extra parameters
output:
    tuple: sample name, path to results folder
    tuple: sample name, path to .json result file
    tuple: sample name, path to .tsv results file
    tuple: sample name, file for json, version file
*/
process nextclade_noprimer {
    container "quay.io/biocontainers/nextclade:3.10.2--h9ee0642_0"
    input:
        tuple val(prefix), path(query), val(ref_prefix), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_nextclade/"), emit: all
        tuple val(prefix), path("${prefix}_nextclade/${prefix}_nextclade.json"), emit: json
        tuple val(prefix), path("${prefix}_nextclade/${prefix}_nextclade.tsv"), emit: tsv
        tuple val(prefix), path("${prefix}_nextclade/${prefix}_nextclade.json"), path("version.txt"), emit: for_json
    script:
        """
        nextclade run ${extra_params} \
            --output-all "${prefix}_nextclade/" \
            --jobs ${task.cpus} \
            --input-dataset ${reference} \
            --output-basename "${prefix}" \
            --output-json "${prefix}_nextclade/${prefix}_nextclade.json" \
            --output-tsv "${prefix}_nextclade/${prefix}_nextclade.tsv" \
            --output-tree "${prefix}_nextclade/${prefix}_nextclade.auspice.json" \
            ${query} \

        nextclade --version > version.txt
        """
}

/* nextclade adapted for irma: clade assignment, mutation calling and sequencing quality checks
homepage: https://clades.nextstrain.org/

input:
    tuple: sample name, path to query sequence (.fasta), reference name,
        path to folder with reference data (see
        https://docs.nextstrain.org/projects/nextclade/en/stable/user/input-files.html),
        path to file with primers (.csv)
    str: extra parameters
output:
    tuple: sample name, path to results folder
    tuple: sample name, path to .json result file
    tuple: sample name, path to .tsv results file
    tuple: sample name, file for json, version file
*/
process nextclade_irma {
    container "quay.io/biocontainers/nextclade:3.10.2--h9ee0642_0"
    input:
        tuple val(prefix), path(query), val(ref_prefix), path(reference)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_${segment}_nextclade/"), emit: all
        tuple val(prefix), path("${prefix}_${segment}_nextclade/${prefix}_${segment}_nextclade.json"), emit: json
        tuple val(prefix), path("${prefix}_${segment}_nextclade/${prefix}_${segment}_nextclade.tsv"), emit: tsv
        tuple val(prefix), path("${prefix}_${segment}_nextclade/${prefix}_${segment}_nextclade.json"), path("version.txt"), emit: for_json
        tuple val(prefix), path("version.txt"), emit: version


    script:
        if ("${query}" == "A_HA_H1.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h1"
        }else if ("${query}" == "A_HA_H2.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h2"
        } else if ("${query}" == "A_HA_H3.bam.fasta") {
            db = "${reference}/h3n2/ha/CY163680"
            segment = "ha_h3"
        }else if ("${query}" == "A_HA_H4.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h4"
        }else if ("${query}" == "A_HA_H5.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h5"
        }else if ("${query}" == "A_HA_H6.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h6"
        }else if ("${query}" == "A_HA_H7.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h7"
        } else if ("${query}" == "A_HA_H8.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h8"
        }else if ("${query}" == "A_HA_H9.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h9"
        }else if ("${query}" == "A_HA_H10.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h10"
        } else if ("${query}" == "A_HA_H11.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h11"
        }else if ("${query}" == "A_HA_H12.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h12"
        } else if ("${query}" == "A_HA_H13.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h13"
        }else if ("${query}" == "A_HA_H14.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h14"
        }else if ("${query}" == "A_HA_H15.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h15"
        }else if ("${query}" == "A_HA_H16.bam.fasta") {
            db = "${reference}/h1n1pdm/ha/CY121680"
            segment = "ha_h16"
        }else if ("${query}" == "A_MP.bam.fasta") {
            db = "${reference}/h1n1pdm/mp"
            segment = "mp"
        } else if ("${query}" == "A_NA_N1.bam.fasta") {
            db = "${reference}/h1n1pdm/na/MW626056"
            segment = "na_n1"
        }else if ("${query}" == "A_NA_N2.bam.fasta") {
            db = "${reference}/h3n2/na/EPI1857215"
            segment = "na_n2"
        }else if ("${query}" == "A_NA_N3.bam.fasta") {
            db = "${reference}/h1n1pdm/na/MW626056"
            segment = "na_n3"
        }else if ("${query}" == "A_NA_N4.bam.fasta") {
            db = "${reference}/h1n1pdm/na/MW626056"
            segment = "na_n4"
        }else if ("${query}" == "A_NA_N5.bam.fasta") {
            db = "${reference}/h1n1pdm/na/MW626056"
            segment = "na_n5"
        }else if ("${query}" == "A_NA_N6.bam.fasta") {
            db = "${reference}/h1n1pdm/na/MW626056"
            segment = "na_n6"
        }else if ("${query}" == "A_NA_N7.bam.fasta") {
            db = "${reference}/h1n1pdm/na/MW626056"
            segment = "na_n7"
        }else if ("${query}" == "A_NA_N8.bam.fasta") {
            db = "${reference}/h1n1pdm/na/MW626056"
            segment = "na_n8"
        }else if ("${query}" == "A_NA_N9.bam.fasta") {
            db = "${reference}/h1n1pdm/na/MW626056"
            segment = "na_n9"
        } else if ("${query}" == "A_NP.bam.fasta") {
            db = "${reference}/h1n1pdm/np"
            segment = "np"
        } else if ("${query}" == "A_NS.bam.fasta") {
            db = "${reference}/h1n1pdm/ns"
            segment = "ns"
        } else if ("${query}" == "A_PA.bam.fasta") {
            db = "${reference}/h1n1pdm/pa"
            segment = "pa"
        } else if ("${query}" == "A_PB1.bam.fasta") {
            db = "${reference}/h1n1pdm/pb1"
            segment = "pb1"
        } else if ("${query}" == "A_PB2.bam.fasta") {
            db = "${reference}/h1n1pdm/pb2"
            segment = "pb2"
        } else if ("${query}" == "B_HA.bam.fasta") {
            db = "${reference}/vic/ha/KX058884"
            segment = "ha"
        } else if ("${query}" == "B_NA.bam.fasta") {
            db = "${reference}/vic/na/CY073894"
            segment = "na"
        } else if ("${query}" == "B_MP.bam.fasta"){
            db = "${reference}/h1n1pdm/mp"
            segment = "mp"
        } else if ("${query}" == "B_NP.bam.fasta") {
            db = "${reference}/h1n1pdm/np"
            segment = "np"
        } else if ("${query}" == "B_NS.bam.fasta") {
            db = "${reference}/h1n1pdm/ns"
            segment = "ns"
        } else if ("${query}" == "B_PA.bam.fasta") {
            db = "${reference}/h1n1pdm/pa"
            segment = "pa"
        } else if ("${query}" == "B_PB1.bam.fasta") {
            db = "${reference}/h1n1pdm/pb1"
            segment = "pb1"
        } else if ("${query}" == "B_PB2.bam.fasta") {
            db = "${reference}/h1n1pdm/pb2"
            segment = "pb2"
        } else {
            db = "${reference}"
            segment = "nan"
        }

        """
        nextclade run ${extra_params} \
            --output-all "${prefix}_nextclade/" \
            --jobs ${task.cpus} \
            --input-dataset ${db} \
            --output-basename "${prefix}_${segment}" \
            --output-json "${prefix}_${segment}_nextclade/${prefix}_${segment}_nextclade.json" \
            --output-tsv "${prefix}_${segment}_nextclade/${prefix}_${segment}_nextclade.tsv" \
            --output-tree "${prefix}_${segment}_nextclade/${prefix}_${segment}_nextclade.auspice.json" \
            ${query} \



        nextclade --version > version.txt
        """
}
