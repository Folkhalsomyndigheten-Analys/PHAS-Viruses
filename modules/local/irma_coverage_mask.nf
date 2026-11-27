/* irma_coverage_mask: Post-Medaka IRMA coverage masking for influenza WGS
 *
 * Applies IRMA per-segment coverage tables to the IRMA ambiguous consensus
 * (bcftools from merged IRMA VCF — preserves IUPAC). Inserts N at internal
 * dropout regions and pads truncated segments to the IRMA reference length.
 */

process irma_coverage_mask {

    tag "${prefix}"
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(ambigous_consensus), path(coverage_tables),
              path(irma_padded), path(irma_reference)
        val(min_depth)
        val(min_run)
        val(pad_to_ref_len)
        val(prefer_padded)
        val(max_n_fraction)
        val(max_n_run)

    output:
        tuple val(prefix), path("${prefix}_consensus.fasta"), emit: consensus
        tuple val(prefix), path("${prefix}_consensus_mask_qc.tsv"), emit: mask_qc_tsv

    script:
    '''
#!/usr/bin/env python3
import glob
import os
import re
import sys

import pandas as pd

prefix = "''' + prefix + '''"
min_depth = int("''' + min_depth.toString() + '''")
min_run = int("''' + min_run.toString() + '''")
pad_to_ref_len = "''' + pad_to_ref_len.toString() + '''".lower() == "true"
prefer_padded = "''' + prefer_padded.toString() + '''".lower() == "true"
max_n_fraction = float("''' + max_n_fraction.toString() + '''")
max_n_run_thresh = int("''' + max_n_run.toString() + '''")

ambig_path = "''' + ambigous_consensus + '''"
reference_path = "''' + irma_reference + '''"
padded_path = "''' + irma_padded + '''"
coverage_files = sorted(glob.glob("*-coverage.txt"))


def read_fasta(path):
    records = []
    header = None
    seq_parts = []
    if not os.path.isfile(path) or os.path.getsize(path) == 0:
        return records
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(seq_parts).upper()))
                header = line[1:].split()[0]
                seq_parts = []
            else:
                seq_parts.append(line)
        if header is not None:
            records.append((header, "".join(seq_parts).upper()))
    return records


def write_fasta(path, records):
    with open(path, "w", encoding="utf-8") as out:
        for header, seq in records:
            out.write(">" + header + "\\n")
            for i in range(0, len(seq), 60):
                out.write(seq[i : i + 60] + "\\n")


def coverage_seg_key(filename):
    base = os.path.basename(filename)
    m = re.search(r"((?:A|B)_[A-Za-z0-9_]+)-coverage\\.txt$", base)
    if m:
        return m.group(1)
    m = re.search(r"((?:A|B)_[A-Za-z0-9_]+)-coverage\\.txt", base)
    return m.group(1) if m else None


def parse_coverage(path):
    try:
        df = pd.read_csv(path, sep="\\t", header=0)
    except Exception as exc:
        print("[WARN] Could not parse %s: %s" % (path, exc), file=sys.stderr)
        return None

    cov_col = None
    for candidate in ["Coverage Depth", "Coverage", "coverage", "Depth", "depth"]:
        if candidate in df.columns:
            cov_col = candidate
            break
    pos_col = None
    for candidate in ["Position", "position", "Pos", "pos"]:
        if candidate in df.columns:
            pos_col = candidate
            break
    if cov_col is None or pos_col is None:
        print("[WARN] Missing columns in %s" % path, file=sys.stderr)
        return None

    out = pd.DataFrame()
    out["pos"] = pd.to_numeric(df[pos_col], errors="coerce").astype("Int64")
    out["cov"] = pd.to_numeric(df[cov_col], errors="coerce").fillna(0)
    out = out.dropna(subset=["pos"]).astype({"pos": int})
    return out.sort_values("pos").reset_index(drop=True)


def mask_low_coverage(seq, cov_df):
    chars = list(seq)
    ref_len = int(cov_df["pos"].max())
    if pad_to_ref_len and len(chars) < ref_len:
        chars.extend(["N"] * (ref_len - len(chars)))
    elif len(chars) > ref_len:
        chars = chars[:ref_len]

    masked_positions = 0
    low_flags = (cov_df["cov"] < min_depth).tolist()
    run_start = None
    for i, is_low in enumerate(low_flags):
        if is_low:
            if run_start is None:
                run_start = i
        else:
            if run_start is not None and (i - run_start) >= min_run:
                for j in range(run_start, i):
                    p = int(cov_df.iloc[j]["pos"]) - 1
                    if 0 <= p < len(chars):
                        if chars[p] != "N":
                            masked_positions += 1
                        chars[p] = "N"
            run_start = None
    if run_start is not None and (len(low_flags) - run_start) >= min_run:
        for j in range(run_start, len(low_flags)):
            p = int(cov_df.iloc[j]["pos"]) - 1
            if 0 <= p < len(chars):
                if chars[p] != "N":
                    masked_positions += 1
                chars[p] = "N"
    return "".join(chars), masked_positions


def max_n_run(seq):
    peak = current = 0
    for char in seq:
        if char in "Nn":
            current += 1
            if current > peak:
                peak = current
        else:
            current = 0
    return peak


def count_edge_ns(sequence):
    leading = len(sequence) - len(sequence.lstrip("Nn"))
    trailing = len(sequence) - len(sequence.rstrip("Nn"))
    return leading, trailing


def build_coverage_lookup():
    lookup = {}
    for f in coverage_files:
        key = coverage_seg_key(f)
        if key:
            lookup[key] = f
    return lookup


ref_records = read_fasta(reference_path)
ambig_lookup = dict(read_fasta(ambig_path))
padded_lookup = dict(read_fasta(padded_path)) if prefer_padded else {}

if not ref_records:
    print("[ERROR] Empty IRMA reference: %s" % reference_path, file=sys.stderr)
    sys.exit(1)
if not ambig_lookup:
    print("[ERROR] Empty ambiguous consensus: %s" % ambig_path, file=sys.stderr)
    sys.exit(1)

cov_lookup = build_coverage_lookup()
out_records = []
qc_records = []

for seg_key, _ref_seq in ref_records:
    base_seq = ambig_lookup.get(seg_key)
    if not base_seq and prefer_padded and seg_key in padded_lookup:
        base_seq = padded_lookup[seg_key]
        print("[INFO] %s: ambiguous missing, using padded consensus as base" % seg_key, file=sys.stderr)
    if not base_seq:
        print("[WARN] No ambiguous sequence for %s, skipping" % seg_key, file=sys.stderr)
        continue

    cov_path = cov_lookup.get(seg_key)
    if cov_path is None:
        print("[WARN] No coverage table for %s, keeping sequence unchanged" % seg_key, file=sys.stderr)
        masked = base_seq
        masked_positions = 0
    else:
        cov_df = parse_coverage(cov_path)
        if cov_df is None or cov_df.empty:
            masked = base_seq
            masked_positions = 0
        else:
            masked, masked_positions = mask_low_coverage(base_seq, cov_df)

    n_count = masked.count("N")
    n_fraction = round(n_count / len(masked), 4) if masked else 0.0
    longest_n_run = max_n_run(masked)
    leading_ns, trailing_ns = count_edge_ns(masked)

    warnings = []
    if n_fraction > max_n_fraction:
        warnings.append("excessive_ns")
    if longest_n_run >= max_n_run_thresh:
        warnings.append("long_n_run")

    print(
        "[INFO] %s: len=%d IUPAC+ACGT preserved, N=%d (frac=%.3f) masked_pos=%d"
        % (seg_key, len(masked), n_count, n_fraction, masked_positions),
        file=sys.stderr,
    )
    out_records.append((seg_key, masked))
    qc_records.append({
        "segment": seg_key,
        "final_sequence_length": len(masked),
        "final_n_count": n_count,
        "final_n_fraction": n_fraction,
        "final_max_n_run": longest_n_run,
        "final_leading_ns": leading_ns,
        "final_trailing_ns": trailing_ns,
        "masked_positions": masked_positions,
        "final_n_warning": ";".join(warnings) if warnings else "",
    })

if not out_records:
    print("[ERROR] No segments produced after masking", file=sys.stderr)
    sys.exit(1)

out_path = "%s_consensus.fasta" % prefix
write_fasta(out_path, out_records)
print("[INFO] Wrote masked consensus: %s (%d segments)" % (out_path, len(out_records)), file=sys.stderr)

qc_path = "%s_consensus_mask_qc.tsv" % prefix
pd.DataFrame(qc_records).to_csv(qc_path, sep="\\t", index=False)
print("[INFO] Wrote mask QC TSV: %s" % qc_path, file=sys.stderr)
    '''
}
