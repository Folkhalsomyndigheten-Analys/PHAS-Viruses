/* sanitize_irma_vcf: Fix malformed INFO fields in IRMA VCF files.
 *
 * IRMA can emit broken INFO tags such as:
 *   PUB=0.01,0.01;,0.02
 * The stray ';' creates an empty/numeric INFO key that bcftools merge
 * cannot parse. When that happens mid-contig, later valid variants on the
 * same contig (including mixed SNPs that should become IUPAC codes) are
 * dropped, so bcftools consensus applies fewer sites than IRMA reports.
 *
 * input:
 *   tuple: sample prefix, path to IRMA VCF (.vcf)
 * output:
 *   tuple: sample prefix, path to sanitized VCF (.vcf)
 */
process sanitize_irma_vcf {
    container "python:3.11"

    input:
        tuple val(prefix), path(vcf)

    output:
        tuple val(prefix), path("${vcf.baseName}.sanitized.vcf"), emit: vcf

    script:
        """
        python3 - ${vcf} ${vcf.baseName}.sanitized.vcf << 'PYTHON_SCRIPT'
from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

KEY_RE = re.compile(r"^[A-Za-z_][A-Za-z0-9_.]*\$")
NUMERIC_RE = re.compile(r"^[+-]?\\d+(?:\\.\\d+)?(?:[eE][+-]?\\d+)?\$")


def sanitize_info(info: str) -> tuple[str, int, int]:
    # Return (cleaned_info, n_dropped, n_repaired_pub).
    tags: list[str] = []
    dropped = 0
    repaired_pub = 0

    for raw in info.split(";"):
        if not raw:
            continue

        # Orphaned ",0.012" / "0.012" tokens from IRMA's PUB=...;,value bug
        orphan = raw[1:] if raw.startswith(",") else raw
        if "=" not in raw and NUMERIC_RE.match(orphan):
            if tags and tags[-1].startswith("PUB="):
                tags[-1] = f"{tags[-1]},{orphan}"
                repaired_pub += 1
            else:
                dropped += 1
            continue

        if "=" not in raw:
            if KEY_RE.match(raw):
                tags.append(raw)
            else:
                dropped += 1
            continue

        key, val = raw.split("=", 1)
        if not KEY_RE.match(key):
            orphan = key[1:] if key.startswith(",") else key
            if NUMERIC_RE.match(orphan) and tags and tags[-1].startswith("PUB="):
                tags[-1] = f"{tags[-1]},{orphan}"
                repaired_pub += 1
            else:
                dropped += 1
            continue

        tags.append(f"{key}={val}")

    return ";".join(tags), dropped, repaired_pub


def sanitize_vcf(src: Path, dst: Path) -> tuple[int, int]:
    dropped_total = 0
    repaired_total = 0
    out_lines: list[str] = []

    for line in src.read_text().splitlines():
        if not line or line.startswith("#"):
            out_lines.append(line)
            continue

        parts = line.split("\\t")
        if len(parts) < 8:
            out_lines.append(line)
            continue

        parts[7], dropped, repaired = sanitize_info(parts[7])
        dropped_total += dropped
        repaired_total += repaired
        out_lines.append("\\t".join(parts))

    dst.write_text("\\n".join(out_lines) + "\\n")
    return dropped_total, repaired_total


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Sanitize malformed INFO fields in IRMA VCF files."
    )
    parser.add_argument("input_vcf", type=Path, help="Input IRMA VCF")
    parser.add_argument("output_vcf", type=Path, help="Output sanitized VCF")
    args = parser.parse_args(argv)

    if not args.input_vcf.is_file():
        print(f"[ERROR] Input VCF not found: {args.input_vcf}", file=sys.stderr)
        return 1

    dropped, repaired = sanitize_vcf(args.input_vcf, args.output_vcf)
    print(
        f"[sanitize_irma_vcf] {args.input_vcf.name}: "
        f"dropped_invalid_info={dropped} repaired_pub_values={repaired} "
        f"-> {args.output_vcf.name}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
PYTHON_SCRIPT
        """
}
