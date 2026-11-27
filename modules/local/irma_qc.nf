/* irma_qc: Per-segment QC evaluation of IRMA consensus output

Reads individual per-segment FASTA files (e.g. A_HA_H1.fasta, A_PB2.fasta)
from irma.out.fasta and their matching coverage tables from irma.out.tables
to compute per-segment QC metrics.

Uses per-segment files directly — NOT the merged amended_consensus.fasta —
so that segment names map cleanly to coverage table filenames by shared stem:
  A_HA_H1.fasta  <->  A_HA_H1-coverage.txt
  A_PB2.fasta    <->  A_PB2-coverage.txt

Does NOT filter or remove any files — all downstream steps run as normal.
Users should review the QC report before interpreting results for any flagged segment.

Thresholds (all configurable via params):
  - params.irma_min_avg_coverage       : minimum mean coverage across the segment (default: 20)
  - params.irma_min_consensus_length   : minimum consensus sequence length in bp (default: 50)
  - params.irma_max_edge_ns            : maximum leading OR trailing N characters (default: 50)
  - params.irma_deletion_hotspot_frac  : mean deletion fraction threshold for hotspot detection (default: 0.30)
  - params.irma_deletion_hotspot_window: sliding window size in bp for hotspot detection (default: 10)

Deletion hotspot detection:
  For each segment, a sliding window of params.irma_deletion_hotspot_window positions is
  applied across the coverage table. At each position, the deletion fraction is computed as
  Deletions / Coverage_Depth. The mean deletion fraction across the window is calculated.
  If any window mean exceeds params.irma_deletion_hotspot_frac, the segment is flagged with
  the peak window mean reported in the deletion_hotspot_max_window_frac column.
  This pattern is consistent with severe inter-sample bleeding (cross-contamination) where
  a co-sequenced sample carries a deletion at that region, creating a mixed read population.
  A flagged segment does not automatically fail QC — it is reported separately so the user
  can assess whether a run-level repeat is warranted.

input:
    tuple val(prefix), path(segment_fastas), path(coverage_tables), path(version_file)
        segment_fastas  -- per-segment FASTA files from irma.out.fasta
        coverage_tables -- IRMA tables/*.txt files from irma.out.tables
        version_file    -- version.txt from irma.out.version
    val(min_avg_coverage)          -- minimum average coverage threshold
    val(min_consensus_length)      -- minimum consensus length threshold
    val(max_edge_ns)               -- maximum edge Ns threshold
    val(deletion_hotspot_frac)     -- deletion hotspot mean fraction threshold
    val(deletion_hotspot_window)   -- deletion hotspot sliding window size

output:
    tuple val(prefix), path("${prefix}_irma_qc.tsv"),  emit: tsv
    tuple val(prefix), path("${prefix}_irma_qc.json"), emit: json
*/

process irma_qc {

    container "quay.io/biocontainers/pandas:1.5.2"

    // QC is advisory — never break the pipeline if this fails
    errorStrategy 'ignore'

    input:
        tuple val(prefix), path(segment_fastas), path(coverage_tables), path(version_file)
        val(min_avg_coverage)
        val(min_consensus_length)
        val(max_edge_ns)
        val(deletion_hotspot_frac)
        val(deletion_hotspot_window)

    output:
        tuple val(prefix), path("${prefix}_irma_qc.tsv"),  emit: tsv
        tuple val(prefix), path("${prefix}_irma_qc.json"), emit: json

    script:
    // Triple-single-quote: Nextflow does NOT interpolate inside '''
    // All Nextflow variables are injected explicitly at the top via string concatenation
    '''
#!/usr/bin/env python3
import json
import os
import sys

import pandas as pd

# ── Inject Nextflow variables ────────────────────────────────────────────────
prefix                   = "''' + prefix + '''"
version_file             = "''' + version_file + '''"
min_avg_coverage         = float("''' + min_avg_coverage.toString() + '''")
min_consensus_length     = int("''' + min_consensus_length.toString() + '''")
max_edge_ns              = int("''' + max_edge_ns.toString() + '''")
deletion_hotspot_frac    = float("''' + deletion_hotspot_frac.toString() + '''")
deletion_hotspot_window  = int("''' + deletion_hotspot_window.toString() + '''")

# ── Helpers ──────────────────────────────────────────────────────────────────

def read_version(path: str) -> str:
    try:
        with open(path) as f:
            for line in f:
                line = line.strip()
                if line:
                    return line
    except Exception as exc:
        print(f"[WARN] Could not read version from {path}: {exc}", file=sys.stderr)
    return "unknown"


def validate_tool_json(core: dict, tool_names: list) -> None:
    for tool_name in tool_names:
        if tool_name not in core:
            raise ValueError(f"Missing top-level key '{tool_name}'")
        block = core[tool_name]
        if "data" not in block:
            raise ValueError(f"'{tool_name}' missing 'data' field")
        if not isinstance(block["data"], list):
            raise ValueError(f"'{tool_name}.data' must be a list")
        for i, row in enumerate(block["data"]):
            if not isinstance(row, dict):
                raise ValueError(f"'{tool_name}.data[{i}]' must be a dict")
        if "version" not in block:
            raise ValueError(f"'{tool_name}' missing 'version' field")
        if not isinstance(block["version"], list):
            raise ValueError(f"'{tool_name}.version' must be a list")


def segment_key_from_fasta(filename: str) -> str:
    """
    Extract the IRMA segment key from a per-segment FASTA filename.
    IRMA names these consistently:
      A_HA_H1.fasta -> A_HA_H1
      A_PB2.fasta   -> A_PB2
      B_HA.fasta    -> B_HA
    Strip all extensions (handles edge cases like A_PB2.bam.fasta).
    """
    base = os.path.basename(filename)
    return base.split(".")[0]


def parse_single_fasta(path: str) -> tuple:
    """
    Read the first (and normally only) sequence from a per-segment FASTA.
    Returns (header, sequence) or (None, None) if the file is empty/missing.
    """
    try:
        with open(path) as f:
            header = None
            seq_parts = []
            for line in f:
                line = line.rstrip()
                if line.startswith(">"):
                    if header is not None:
                        break  # only need the first record per segment file
                    header = line[1:]
                else:
                    seq_parts.append(line)
            if header is not None:
                return header, "".join(seq_parts)
    except Exception as exc:
        print(f"[WARN] Could not read FASTA {path}: {exc}", file=sys.stderr)
    return None, None


def parse_coverage_table(coverage_txt: str) -> pd.DataFrame:
    """
    Parse an IRMA coverage table (*-coverage.txt).
    Returns a DataFrame with standardised column names, or None on failure.
    Standardised columns: position, coverage_depth, deletions
    """
    try:
        df = pd.read_csv(coverage_txt, sep="\t", header=0)
        print(f"[INFO] Columns in {os.path.basename(coverage_txt)}: {list(df.columns)}",
              file=sys.stderr)

        # Standardise coverage depth column name
        cov_col = None
        for candidate in ["Coverage Depth", "Coverage", "coverage", "Depth", "depth"]:
            if candidate in df.columns:
                cov_col = candidate
                break
        if cov_col is None:
            print(f"[WARN] No coverage column found in {coverage_txt}", file=sys.stderr)
            return None

        # Standardise deletions column name
        del_col = None
        for candidate in ["Deletions", "deletions", "Deletion", "deletion"]:
            if candidate in df.columns:
                del_col = candidate
                break

        # Standardise position column name
        pos_col = None
        for candidate in ["Position", "position", "Pos", "pos"]:
            if candidate in df.columns:
                pos_col = candidate
                break

        result = pd.DataFrame()
        result["coverage_depth"] = pd.to_numeric(df[cov_col], errors="coerce").fillna(0)

        if del_col is not None:
            result["deletions"] = pd.to_numeric(df[del_col], errors="coerce").fillna(0)
        else:
            print(f"[WARN] No deletions column found in {coverage_txt} — "
                  f"deletion hotspot detection disabled for this segment", file=sys.stderr)
            result["deletions"] = 0.0

        if pos_col is not None:
            result["position"] = pd.to_numeric(df[pos_col], errors="coerce")
        else:
            result["position"] = range(1, len(result) + 1)

        return result

    except Exception as exc:
        print(f"[WARN] Could not parse coverage table {coverage_txt}: {exc}", file=sys.stderr)
        return None


def compute_mean_coverage(df: pd.DataFrame):
    """Compute mean coverage depth from a parsed coverage DataFrame."""
    if df is None or df.empty:
        return None
    return round(float(df["coverage_depth"].mean()), 2)


def detect_deletion_hotspot(df: pd.DataFrame, window: int, threshold: float) -> tuple:
    """
    Scan the coverage table for deletion hotspots using a sliding window.

    At each position, deletion fraction = deletions / coverage_depth.
    Positions with zero coverage are excluded (deletion fraction = 0).
    The mean deletion fraction across each window of `window` positions is computed.
    Returns (hotspot_detected: bool, peak_window_mean: float).

    Background:
      A high localised deletion fraction (>threshold across a window of positions)
      is consistent with severe inter-sample bleeding where a co-sequenced sample
      carries a deletion at that region, creating a ~50/50 mixed read population.
      This pattern cannot be resolved by IRMA and produces chimeric assemblies.
    """
    if df is None or df.empty:
        return False, 0.0

    # Compute per-position deletion fraction, excluding zero-coverage positions
    depth = df["coverage_depth"].values
    deletions = df["deletions"].values

    del_frac = []
    for d, cov in zip(deletions, depth):
        if cov > 0:
            del_frac.append(d / cov)
        else:
            del_frac.append(0.0)

    if len(del_frac) < window:
        # Segment shorter than window — use the whole segment as one window
        mean_frac = sum(del_frac) / len(del_frac) if del_frac else 0.0
        detected = mean_frac >= threshold
        return detected, round(mean_frac, 4)

    # Sliding window — compute mean deletion fraction across each window
    peak = 0.0
    for i in range(len(del_frac) - window + 1):
        window_mean = sum(del_frac[i:i + window]) / window
        if window_mean > peak:
            peak = window_mean

    detected = peak >= threshold
    return detected, round(peak, 4)


def count_edge_ns(sequence: str) -> tuple:
    """Return (leading_ns, trailing_ns) for a sequence string."""
    leading  = len(sequence) - len(sequence.lstrip("Nn"))
    trailing = len(sequence) - len(sequence.rstrip("Nn"))
    return leading, trailing


def evaluate_segment(
    seg_key: str,
    sequence: str,
    mean_coverage,
    hotspot_detected: bool,
    peak_window_frac: float,
    min_avg_cov: float,
    min_len: int,
    max_edge: int,
) -> dict:
    """Apply QC thresholds and return a per-segment result record."""
    seq_len = len(sequence)
    leading_ns, trailing_ns = count_edge_ns(sequence)
    failures = []

    if mean_coverage is None:
        failures.append("coverage_data_missing")
    elif mean_coverage < min_avg_cov:
        failures.append(f"avg_coverage={mean_coverage:.1f} < {min_avg_cov:.0f}")

    if seq_len < min_len:
        failures.append(f"length={seq_len} < {min_len}")

    if leading_ns > max_edge:
        failures.append(f"leading_ns={leading_ns} > {max_edge}")

    if trailing_ns > max_edge:
        failures.append(f"trailing_ns={trailing_ns} > {max_edge}")

    status = "pass" if not failures else "filtered"
    reason = "; ".join(failures) if failures else ""

    # Deletion hotspot is reported as a separate warning column — it does NOT
    # change the status to filtered, because:
    # (a) the assembly may still be usable for the non-deleted haplotype
    # (b) the flag is a run-level indicator, not a segment-level assembly failure
    # Users should assess whether a run repeat is warranted when this is flagged.
    deletion_warning = "possible_bleeding_hotspot" if hotspot_detected else ""

    return {
        "prefix":                        prefix,
        "segment":                       seg_key,
        "status":                        status,
        "reason":                        reason,
        "deletion_hotspot_warning":      deletion_warning,
        "deletion_hotspot_max_window_frac": peak_window_frac,
        "avg_coverage":                  mean_coverage if mean_coverage is not None else "NA",
        "sequence_length":               seq_len,
        "leading_ns":                    leading_ns,
        "trailing_ns":                   trailing_ns,
    }


# ── Main logic ───────────────────────────────────────────────────────────────

version = read_version(version_file)
print(f"[INFO] IRMA version: {version}", file=sys.stderr)
print(
    f"[INFO] Thresholds — min_avg_coverage: {min_avg_coverage}, "
    f"min_consensus_length: {min_consensus_length}, "
    f"max_edge_ns: {max_edge_ns}, "
    f"deletion_hotspot_frac: {deletion_hotspot_frac}, "
    f"deletion_hotspot_window: {deletion_hotspot_window}",
    file=sys.stderr,
)

cwd = os.getcwd()

# ── Find per-segment FASTA files ─────────────────────────────────────────────
# Staged by Nextflow from irma.out.fasta, e.g.:
#   A_HA_H1.fasta, A_MP.fasta, A_NA_N1.fasta, A_NP.fasta ...
# Exclude merged/pipeline-generated files — these start with "Infl_" or are
# known merged IRMA outputs (IRMA_reference.fasta, amended_consensus.fasta).
fasta_files = sorted([
    f for f in os.listdir(cwd)
    if f.endswith(".fasta")
    and not f.startswith("Infl_")
    and f not in ("IRMA_reference.fasta", "amended_consensus.fasta")
])
print(f"[INFO] Found {len(fasta_files)} per-segment FASTA(s): {fasta_files}", file=sys.stderr)

# ── Build coverage table lookup: seg_key -> parsed DataFrame ─────────────────
# IRMA names coverage files as: A_HA_H1-coverage.txt, A_PB2-coverage.txt
# Stripping "-coverage.txt" gives the exact same stem as the FASTA basename —
# direct match, no fuzzy logic required.
coverage_dfs = {}
for f in os.listdir(cwd):
    if f.endswith("-coverage.txt"):
        seg_key = f.replace("-coverage.txt", "")
        df = parse_coverage_table(os.path.join(cwd, f))
        coverage_dfs[seg_key] = df

print(f"[INFO] Coverage lookup keys: {list(coverage_dfs.keys())}", file=sys.stderr)

# ── Evaluate each segment ─────────────────────────────────────────────────────
records = []
for fasta_file in fasta_files:
    seg_key = segment_key_from_fasta(fasta_file)
    header, sequence = parse_single_fasta(os.path.join(cwd, fasta_file))

    if sequence is None:
        print(f"[WARN] No sequence parsed from {fasta_file} — skipping", file=sys.stderr)
        continue

    # Direct stem-match lookup
    cov_df = coverage_dfs.get(seg_key)
    if cov_df is None:
        print(f"[WARN] No coverage table found for segment key '{seg_key}'", file=sys.stderr)

    mean_cov = compute_mean_coverage(cov_df)

    # Deletion hotspot detection
    hotspot_detected, peak_window_frac = detect_deletion_hotspot(
        cov_df, deletion_hotspot_window, deletion_hotspot_frac
    )
    if hotspot_detected:
        print(
            f"[WARN] {seg_key}: deletion hotspot detected — "
            f"peak window mean deletion fraction: {peak_window_frac:.3f} "
            f"(threshold: {deletion_hotspot_frac}) — possible bleeding/contamination",
            file=sys.stderr,
        )

    record = evaluate_segment(
        seg_key=seg_key,
        sequence=sequence,
        mean_coverage=mean_cov,
        hotspot_detected=hotspot_detected,
        peak_window_frac=peak_window_frac,
        min_avg_cov=min_avg_coverage,
        min_len=min_consensus_length,
        max_edge=max_edge_ns,
    )
    records.append(record)
    print(
        f"[INFO] {seg_key}: status={record['status']}, "
        f"deletion_warning={record['deletion_hotspot_warning'] or 'none'} "
        f"(peak_frac={peak_window_frac:.3f}), "
        f"coverage={record['avg_coverage']}, length={record['sequence_length']}, "
        f"leading_ns={record['leading_ns']}, trailing_ns={record['trailing_ns']}",
        file=sys.stderr,
    )

if not records:
    print("[WARN] No segments evaluated — emitting empty QC report", file=sys.stderr)

# ── Write TSV ─────────────────────────────────────────────────────────────────
tsv_path = f"{prefix}_irma_qc.tsv"
try:
    df_out = pd.DataFrame(records)
    df_out.to_csv(tsv_path, sep="\t", index=False)
    print(f"[INFO] Written QC TSV: {tsv_path} ({len(records)} segments)", file=sys.stderr)
except Exception as exc:
    print(f"[ERROR] Could not write TSV {tsv_path}: {exc}", file=sys.stderr)
    sys.exit(1)

# ── Write JSON ────────────────────────────────────────────────────────────────
json_path = f"{prefix}_irma_qc.json"
core = {
    "irma_qc": {
        "data":    records,
        "version": [version],
    }
}

try:
    validate_tool_json(core, list(core.keys()))
except ValueError as exc:
    print(f"[ERROR] JSON schema violation: {exc}", file=sys.stderr)
    sys.exit(1)

try:
    with open(json_path, "w") as f:
        json.dump(core, f, indent=2)
    print(f"[INFO] Written QC JSON: {json_path}", file=sys.stderr)
except Exception as exc:
    print(f"[ERROR] Could not write JSON {json_path}: {exc}", file=sys.stderr)
    sys.exit(1)
    '''
}

/* merge_irma_qc: Merge pre-assembly IRMA QC with post-mask consensus N metrics */

process merge_irma_qc {

    tag "${prefix}"
    container "quay.io/biocontainers/pandas:1.5.2"
    errorStrategy 'ignore'

    publishDir "${params.output}/irma/qc", mode: 'copy', overwrite: true

    input:
        tuple val(prefix), path(irma_qc_tsv), path(irma_qc_json), path(mask_qc_tsv)

    output:
        tuple val(prefix), path("${prefix}_irma_qc.tsv"), emit: tsv
        tuple val(prefix), path("${prefix}_irma_qc.json"), emit: json

    script:
    '''
#!/usr/bin/env python3
import json
import os
import sys

import pandas as pd

prefix = "''' + prefix + '''"
irma_qc_tsv = "''' + irma_qc_tsv + '''"
irma_qc_json = "''' + irma_qc_json + '''"
mask_qc_tsv = "''' + mask_qc_tsv + '''"


def validate_tool_json(core, tool_names):
    for tool_name in tool_names:
        if tool_name not in core:
            raise ValueError("Missing top-level key '%s'" % tool_name)
        block = core[tool_name]
        if "data" not in block or not isinstance(block["data"], list):
            raise ValueError("'%s.data' must be a list" % tool_name)
        if "version" not in block or not isinstance(block["version"], list):
            raise ValueError("'%s.version' must be a list" % tool_name)


irma_df = pd.read_csv(irma_qc_tsv, sep="\\t")
mask_df = pd.read_csv(mask_qc_tsv, sep="\\t")

merged = irma_df.merge(mask_df, on="segment", how="left")

for col in [
    "final_n_count", "final_n_fraction", "final_max_n_run",
    "final_leading_ns", "final_trailing_ns", "masked_positions", "final_n_warning",
]:
    if col not in merged.columns:
        merged[col] = ""

out_tsv = "%s_irma_qc.tsv" % prefix
merged.to_csv(out_tsv, sep="\\t", index=False)

with open(irma_qc_json, encoding="utf-8") as fh:
    core = json.load(fh)

version = core.get("irma_qc", {}).get("version", ["unknown"])
records = merged.where(pd.notnull(merged), None).to_dict(orient="records")
core["irma_qc"]["data"] = records

validate_tool_json(core, ["irma_qc"])

out_json = "%s_irma_qc.json" % prefix
with open(out_json, "w", encoding="utf-8") as fh:
    json.dump(core, fh, indent=2)

print("[INFO] Merged IRMA QC for %s (%d segments)" % (prefix, len(records)), file=sys.stderr)
    '''
}
