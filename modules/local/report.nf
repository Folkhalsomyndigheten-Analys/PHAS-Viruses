process report {
    container "marcelapereira/bfx-r-tidyverse:4.4.0"
    input:
        path(template_flu)
        path(template_sarscov2)
        path(css)
        path(utils)
        val(pipeline_version)
        tuple val(prefix), path(results_json), path(coverage), path(qc) 
        path(reference_genome)
        path(reference_annotation)
        val(pathogen)
        val(workflow_type)
        path(primers)
    output:
        tuple val(prefix), path("${prefix}_report.html"), emit: report
    script:
        """
        #!/usr/local/bin/Rscript
        
        # Select template based on pathogen
        template_file <- if ("${pathogen}" == "flu") {
            "${template_flu}"
        } else if ("${pathogen}" == "SARS-CoV-2") {
            "${template_sarscov2}"
        } else {
            stop("Unknown pathogen: ${pathogen}")
        }
        
        # Copy files
        file.copy(template_file, paste0(getwd(), "/template.Rmd"))
        file.copy("${css}", paste0(getwd(), "/styles.css"))
        file.copy("${utils}", paste0(getwd(), "/functions.R"))
        
        rmarkdown::render( 
            input = "template.Rmd", 
            envir = new.env(),
            params = list(
                pipeline_version = "${pipeline_version}",
                workflow_type = "${workflow_type}",
                results_json = "${results_json}",
                primers = "${primers}", 
                reference_genome = "${reference_genome}",
                reference_annotation = "${reference_annotation}",
                coverage = "${coverage}",
                pathogen = "${pathogen}",
                fastqc = "${qc}"
            ),
            knit_root_dir = getwd(),
            output_dir = getwd(),
            output_file = "${prefix}_report.html"
        )
        """
}
