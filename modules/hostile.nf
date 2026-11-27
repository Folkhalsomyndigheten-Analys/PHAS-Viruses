/* hostile: remove host sequences from short and long read FASTQ files
homepage: https://github.com/bede/hostile

input:
    tuple: sample name, list of reads in fastq(.gz) format
    bool: is the input single end reads or not
    path: directory containing a pre-downloaded hostile index
          (expects <name>.fa.gz for minimap2 and <name>.*.bt2 for bowtie2)
    str: aligner - one of 'auto', 'bowtie2', 'minimap2'
         use 'bowtie2' for single-end short reads (e.g. Ion)
    str: extra parameters
output:
    tuple: sample name, list of cleaned reads in fastq.gz format
    tuple: sample name, json summary file, version file
*/
process hostile {
    container "quay.io/biocontainers/hostile:2.0.2--pyhdfd78af_0"
    input:
        tuple val(prefix), path(reads)
        val(single_end)
        path(index_dir)
        val(aligner)
        val(extra_params)
    output:
        tuple val(prefix), path("${prefix}_clean*.fastq.gz"), emit: reads
        tuple val(prefix), path("${prefix}_hostile.json"), path("version.txt"), emit: for_json
    script:
        def fq2 = single_end ? '' : "--fastq2 \"${reads[1]}\""
        def aligner_opt = (aligner && aligner != "auto") ? "--aligner ${aligner}" : ''
        // Bowtie2 wants the index prefix (no .N.bt2); minimap2 wants the fasta
        def use_bowtie = (aligner == "bowtie2") || (!single_end)
        """
        # Resolve index basename from staged directory.
        # Prefer *.fa.gz; when falling back to Bowtie2 files, ignore *.rev.1.bt2
        # so we do not pick up a false "...rev" prefix.
        index_prefix=\$(find -L "${index_dir}" -maxdepth 1 -type f -name '*.fa.gz' ! -name '*.rev.fa.gz' | head -n 1 | sed 's/\\.fa\\.gz\$//')
        if [ -z "\${index_prefix}" ]; then
            index_prefix=\$(find -L "${index_dir}" -maxdepth 1 -type f -name '*.1.bt2' ! -name '*.rev.1.bt2' | head -n 1 | sed 's/\\.1\\.bt2\$//')
        fi
        if [ -z "\${index_prefix}" ]; then
            echo "No hostile index files found under ${index_dir}" >&2
            exit 1
        fi

        if [ "${use_bowtie}" = "true" ]; then
            index_path="\${index_prefix}"
        else
            index_path="\${index_prefix}.fa.gz"
        fi

        # Hostile always initialises a cache dir; container HOME may be "/"
        mkdir -p .hostile_cache cleaned
        export HOME="\$(pwd)/.hostile_cache"
        export XDG_DATA_HOME="\${HOME}/.local/share"
        export HOSTILE_CACHE_DIR="\${XDG_DATA_HOME}/hostile"
        mkdir -p "\${HOSTILE_CACHE_DIR}"

        echo "Using hostile index: \${index_path}"

        hostile clean \
            ${extra_params} \
            --airplane \
            ${aligner_opt} \
            -t "${task.cpus}" \
            --index "\${index_path}" \
            --fastq1 "${reads[0]}" \
            ${fq2} \
            -o cleaned \
            --force \
            > "${prefix}_hostile.json"

        # Normalise output names for the pipeline
        if [ "${single_end}" = "true" ]; then
            mv cleaned/*.clean*.fastq.gz "${prefix}_clean.fastq.gz"
        else
            mv cleaned/*clean_1.fastq.gz "${prefix}_clean_R1.fastq.gz"
            mv cleaned/*clean_2.fastq.gz "${prefix}_clean_R2.fastq.gz"
        fi

        hostile --version 2>&1 | tee version.txt
        """
}
