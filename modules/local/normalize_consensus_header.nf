/* normalize_consensus_header: rewrite the first FASTA record header to the sample id (prefix).
   Downstream tools (Nextclade, Pangolin) use this header as seqName / taxon.
   Does not alter sequence lines.
*/
process normalize_consensus_header {
    tag "${prefix}"
    container "python:3.11"

    input:
        tuple val(prefix), path(fasta)

    output:
        tuple val(prefix), path("${prefix}_consensus.fasta"), emit: consensus

    script:
        """
        export NF_SAMPLE_PREFIX='${prefix}'
        python3 << 'PY'
        import os

        prefix = os.environ.get("NF_SAMPLE_PREFIX", "sample")
        in_path = "${fasta}"
        out_path = f"{prefix}_consensus.fasta"

        # Read fully first (input name may match output; avoids clobbering while reading).
        with open(in_path, "r", encoding="utf-8", errors="replace") as inf:
            lines = inf.readlines()
        if not lines:
            open(out_path, "w", encoding="utf-8").close()
        else:
            if lines[0].lstrip().startswith(">"):
                lines[0] = ">" + prefix + "\\n"
            with open(out_path, "w", encoding="utf-8") as outf:
                outf.writelines(lines)
        PY
        """
}
