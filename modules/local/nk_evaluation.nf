/* NK Evaluation Processes

   These processes create complete final reports for negative control samples.
   Reports match the JSON structure of normal sample outputs.
*/

/* evaluate_nk_complete_flu: Complete evaluation and report generation for flu NK

Creates a JSON matching the exact structure of normal sample outputs,
with NK-specific evaluation data.

input:
    tuple: sample prefix, IRMA folder
    tuple: sample prefix, IRMA BAM files
    tuple: sample prefix, fastqc results, version
    tuple: sample prefix, IRMA version
    val: platform
    val: pathogen
output:
    Saves JSON and HTML directly to outputs/nk_controls/
*/
process evaluate_nk_complete_flu {
    container "quay.io/biocontainers/pandas:1.5.2"
    errorStrategy 'ignore'  // Continue even if evaluation fails

    input:
        tuple val(prefix), path(folder)
        tuple val(prefix2), path(bam)
        tuple val(prefix3), path(fastqc_files), path("fastqc_version.txt")
        tuple val(prefix4), path("irma_version.txt")
        val(platform)
        val(pathogen)

    output:
        path("*.json"), emit: json
        path("*.html"), emit: html

script:
    '''
#!/usr/bin/env python3
import os
import json
import re
from datetime import datetime

prefix = "''' + prefix + '''"
platform = "''' + platform + '''"
pathogen = "''' + pathogen + '''"

# Check if IRMA produced any output
folder_path = "''' + folder + '''"
bam_files = []

# First, check if IRMA even ran successfully
irma_status_file = os.path.join(folder_path, "irma_status.txt")
irma_failed = os.path.exists(irma_status_file)

if irma_failed:
    # IRMA produced no output - this is GOOD for NK!
    segment_count = 0
    has_h = False
    has_n = False
    status = "PASS"
    message = "No IRMA output detected - clean negative control (no viral sequences)"
    status_emoji = "✅"
    irma_note = "IRMA produced no output (expected for clean NK samples)"

elif os.path.exists(folder_path) and os.path.isdir(folder_path):
    # IRMA ran and produced output - evaluate it
    for f in os.listdir(folder_path):
        if f.endswith('.bam') and f != 'empty_placeholder.bam':  # Filter out placeholder
            full_path = os.path.join(folder_path, f)
            if os.path.getsize(full_path) > 0:
                bam_files.append(f)

    segment_count = len(bam_files)

    # Check for H and N segments
    has_h = False
    has_n = False
    for f in bam_files:
        if re.search(r'(?:HA|H[0-9]+)', f, re.IGNORECASE):
            has_h = True
        if re.search(r'(?:NA|N[0-9]+)', f, re.IGNORECASE):
            has_n = True

    # Determine status based on segments found
    if segment_count == 0:
        status = "PASS"
        message = "No viral segments detected"
        status_emoji = "✅"
        irma_note = "IRMA folder empty - no segments found"
    elif segment_count <= 1:
        status = "PASS"
        message = f"Single segment detected (likely artifact)"
        status_emoji = "✅"
        irma_note = f"IRMA detected {segment_count} segment (artifact)"
    elif segment_count <= 3 and not (has_h and has_n):
        status = "WARNING"
        message = f"{segment_count} segments detected (incomplete virus)"
        status_emoji = "⚠️"
        irma_note = f"IRMA detected {segment_count} segments"
    elif has_h and has_n:
        status = "CONTAMINATED"
        message = f"Complete influenza detected: {segment_count} segments including H+N"
        status_emoji = "🚫"
        irma_note = f"IRMA detected complete virus ({segment_count} segments)"
    else:
        status = "CONTAMINATED"
        message = f"{segment_count} segments detected"
        status_emoji = "🚫"
        irma_note = f"IRMA detected {segment_count} segments"
else:
    # Folder doesn't exist at all
    segment_count = 0
    has_h = False
    has_n = False
    status = "PASS"
    message = "IRMA folder not found - no viral sequences"
    status_emoji = "✅"
    irma_note = "IRMA output folder not created"

# Read IRMA version
irma_ver = "unknown"
try:
    with open("irma_version.txt", "r") as f:
        irma_ver = f.read().strip()
except:
    pass

# Read FastQC version
fastqc_ver = "unknown"
try:
    with open("fastqc_version.txt", "r") as f:
        fastqc_ver = f.read().strip()
except:
    pass

# Create complete JSON structure
report = {
    "sample_name": prefix,
    "run_name": "",
    "pipeline": "PHAS-Viruses",
    "pipeline_version": "1.2.3",
    "platform": platform,
    "target": pathogen,
    "sample_type": "NEGATIVE_CONTROL",
    "primary_result": "H?N?",
    "secondary_result": f"NEGATIVE_CONTROL - {status} ({message})",
    "qc": {
        "sqs": 0.0,
        "lqs": 0.0
    },
    "results": {
        "fastqc": {
            "version": [fastqc_ver],
            "data": {}
        },
        "fastp": {
            "version": [],
            "data": {}
        },
        "hostile": {
            "version": [],
            "data": {}
        },
        "bcftools_ambigous_consensus": {
            "data": "",
            "version": ""
        },
        "irma_vcf": {
            "data": {
                "vcf": []
            },
            "version": [irma_ver]
        },
        "irma": {
            "data": {
                "allAlleles": [],
                "coverage": [],
                "deletions": [],
                "insertions": [],
                "variants": [],
                "READ_COUNTS": [],
                "amended_consensus": [],
                "note": "IRMA run for contamination detection only"
            },
            "version": [irma_ver]
        },
        "samtools": {
            "version": ""
        },
        "ivar": {
            "version": ""
        },
        "nextclade": {
            "version": ["skipped_for_nk"],
            "data": []
        },
        "nk_evaluation": {
            "version": ["nk_detection_v1.0"],
            "data": {
                "sample_id": prefix,
                "status": status,
                "message": message,
                "segments_detected": segment_count,
                "has_h_segment": has_h,
                "has_n_segment": has_n,
                "evaluation_date": datetime.now().isoformat(),
                "bam_files_found": bam_files
            }
        }
    },
    "extra": {},
    "trace": {},
    "schema_version": "1.0.0"
}

# Write JSON - use Python variable prefix, not ${prefix}
with open(f"{prefix}_NK_results.json", "w") as f:
    json.dump(report, f, indent=2)

# Create HTML report
html_template = """<!DOCTYPE html>
<html>
<head>
    <title>NK Report - {prefix}</title>
    <meta charset="UTF-8">
    <style>
        body {{ font-family: Arial, sans-serif; margin: 0; padding: 20px; background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); min-height: 100vh; }}
        .container {{ max-width: 1000px; margin: 0 auto; background: white; padding: 0; border-radius: 12px; box-shadow: 0 10px 40px rgba(0,0,0,0.3); overflow: hidden; }}
        .header {{ background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; padding: 40px; }}
        .header h1 {{ margin: 0; font-size: 42px; font-weight: 300; }}
        .header p {{ margin: 10px 0 0 0; opacity: 0.95; }}
        .content {{ padding: 40px; }}
        .status-box {{ padding: 30px; border-radius: 12px; margin: 0 0 40px 0; text-align: center; border: 3px solid; }}
        .status-PASS {{ background: linear-gradient(135deg, #d4edda 0%, #c3e6cb 100%); border-color: #28a745; color: #155724; }}
        .status-WARNING {{ background: linear-gradient(135deg, #fff3cd 0%, #ffeaa7 100%); border-color: #ffc107; color: #856404; }}
        .status-CONTAMINATED {{ background: linear-gradient(135deg, #f8d7da 0%, #f5c6cb 100%); border-color: #dc3545; color: #721c24; }}
        .status-box h2 {{ margin: 0 0 15px 0; font-size: 48px; }}
        .status-box p {{ margin: 0; font-size: 20px; }}
        table {{ width: 100%; border-collapse: collapse; margin: 20px 0; box-shadow: 0 2px 8px rgba(0,0,0,0.1); }}
        th, td {{ padding: 16px; text-align: left; border-bottom: 1px solid #e0e0e0; }}
        th {{ background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; }}
        .metric {{ font-weight: 600; color: #667eea; }}
        .value-good {{ color: #28a745; font-weight: 600; }}
        .value-bad {{ color: #dc3545; font-weight: 600; }}
        .file-list {{ background: #f8f9fa; padding: 20px; border-radius: 8px; margin: 10px 0; border-left: 4px solid #667eea; }}
        .badge {{ display: inline-block; padding: 4px 12px; border-radius: 12px; font-size: 12px; font-weight: 600; }}
        .badge-pass {{ background-color: #28a745; color: white; }}
        .badge-fail {{ background-color: #dc3545; color: white; }}
        .footer {{ margin-top: 40px; padding: 30px 40px; background-color: #f8f9fa; color: #666; }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>🧪 Negative Control Report</h1>
            <p><strong>Sample:</strong> {prefix} | <strong>Platform:</strong> {platform}</p>
        </div>
        <div class="content">
            <div class="status-box status-{status}">
                <h2>{status_emoji} {status}</h2>
                <p>{message}</p>
            </div>
            <table>
                <tr><th>Metric</th><th>Value</th><th>Status</th></tr>
                <tr>
                    <td class="metric">Segments</td>
                    <td><strong>{segment_count}</strong></td>
                    <td><span class="badge {seg_badge}">{seg_text}</span></td>
                </tr>
                <tr>
                    <td class="metric">H Segment</td>
                    <td class="{h_class}">{h_text}</td>
                    <td><span class="badge {h_badge}">{h_status}</span></td>
                </tr>
                <tr>
                    <td class="metric">N Segment</td>
                    <td class="{n_class}">{n_text}</td>
                    <td><span class="badge {n_badge}">{n_status}</span></td>
                </tr>
            </table>
            <div class="file-list">
                <strong>Detected Files:</strong><br>
                {file_list}
            </div>
        </div>
        <div class="footer">
            <p><strong>Pipeline:</strong> PHAS-Viruses | <strong>IRMA:</strong> {irma_ver}</p>
        </div>
    </div>
</body>
</html>"""

# Prepare HTML variables
html_vars = {
    "prefix": prefix,
    "platform": platform,
    "status": status,
    "status_emoji": status_emoji,
    "message": message,
    "segment_count": segment_count,
    "seg_badge": "badge-pass" if segment_count <= 1 else "badge-fail",
    "seg_text": "Expected" if segment_count <= 1 else "Contamination",
    "h_class": "value-bad" if has_h else "value-good",
    "h_text": "✓ Present" if has_h else "✗ Absent",
    "h_badge": "badge-fail" if has_h else "badge-pass",
    "h_status": "FAIL" if has_h else "PASS",
    "n_class": "value-bad" if has_n else "value-good",
    "n_text": "✓ Present" if has_n else "✗ Absent",
    "n_badge": "badge-fail" if has_n else "badge-pass",
    "n_status": "FAIL" if has_n else "PASS",
    "file_list": "<br>".join(f"📄 {f}" for f in bam_files) if bam_files else "✅ No files detected",
    "irma_ver": irma_ver
}

html = html_template.format(**html_vars)

# Write HTML - use Python variable prefix
with open(f"{prefix}_NK_report.html", "w") as f:
    f.write(html)

print(f"✅ NK evaluation complete for {prefix}: {status}")
print(f"   Message: {message}")
print(f"   Segments: {segment_count}")
        '''
}

/* nk_sarscov2_idxstats: samtools idxstats for NK SARS evaluation (samtools-only image; no pysam). */
process nk_sarscov2_idxstats {
    container "quay.io/biocontainers/samtools:1.21--h50ea8bc_0"
    errorStrategy 'ignore'

    input:
        tuple val(prefix), path(bam), path(bam_index)

    output:
        tuple val(prefix), path("${prefix}_idxstats.tsv"), emit: idx

    script:
        """
        samtools idxstats ${bam} > ${prefix}_idxstats.tsv
        """
}

/* evaluate_nk_complete_sarscov2: Complete evaluation and report for SARS-CoV-2 NK

Creates a JSON matching the exact structure of normal sample outputs,
with NK-specific evaluation data.

input:
    tuple: sample prefix, idxstats.tsv from samtools idxstats
    tuple: sample prefix, fastqc results, version
    tuple: reference name, reference path
    val: platform
    val: pathogen
output:
    Saves JSON and HTML directly to outputs/nk_controls/
*/


process evaluate_nk_complete_sarscov2 {
    // Same Python stack as flu NK; counts come from precomputed idxstats (no pysam / no pip at runtime)
    container "quay.io/biocontainers/pandas:1.5.2"
    errorStrategy 'ignore'

    input:
        tuple val(prefix), path(idxstats)
        tuple val(prefix2), path(fastqc_files), path("fastqc_version.txt")
        tuple val(ref_name), path(reference)
        val(platform)
        val(pathogen)

    output:
        path("*.json"), emit: json
        path("*.html"), emit: html
    script:
        def samplePrefix = prefix
        def samplePlatform = platform
        def samplePathogen = pathogen
        def idxstatsPath = idxstats.toString()

        '''
#!/usr/bin/env python3
import json
from datetime import datetime

def count_reads_from_idxstats(idx_path):
    """Same totals as pysam.idxstats: sum mapped/unmapped columns from samtools idxstats output."""
    mapped = 0
    unmapped = 0
    with open(idx_path) as fh:
        for line in fh:
            parts = line.strip().split()
            if len(parts) < 4:
                continue
            mapped += int(parts[2])
            unmapped += int(parts[3])
    total = mapped + unmapped
    return mapped, total


prefix = "''' + samplePrefix + '''"
platform = "''' + samplePlatform + '''"
pathogen = "''' + samplePathogen + '''"
idxstats_path = "''' + idxstatsPath + '''"

mapped, total = count_reads_from_idxstats(idxstats_path)
aligned_count = mapped
total_count = total
if total_count <= 0:
    align_rate = 0.0
else:
    align_rate = round((aligned_count * 100.0) / total_count, 2)

if aligned_count == 0:
    status = "PASS"
    message = "No SARS-CoV-2 detected"
    status_emoji = "✅"
elif aligned_count <= 100:
    status = "PASS"
    message = f"Minimal alignments: {aligned_count} reads (likely background)"
    status_emoji = "✅"
elif align_rate < 5.0:
    status = "WARNING"
    message = f"Low alignment rate: {align_rate}%, {aligned_count} reads"
    status_emoji = "⚠️"
else:
    status = "CONTAMINATED"
    message = f"{aligned_count} reads aligned ({align_rate}% rate) - SARS-CoV-2 detected!"
    status_emoji = "🚫"

fastqc_ver = "unknown"
try:
    with open("fastqc_version.txt", "r") as f:
        fastqc_ver = f.read().strip()
except OSError:
    pass

# Toolchain version placeholders aligned with typical PHAS-Viruses SARS ONT outputs (schema / data lake).
V_NEXTCLADE = "nextclade 3.10.2"
V_PANGOLIN = ["pangolin 4.4", "pangolin-data 1.38"]


def results_stub_nanopore():
    nc_ver = [V_NEXTCLADE]
    return {
        "fastqc": {"version": [fastqc_ver], "data": {}},
        "minimap2": {"version": ["2.26-r1175"]},
        "samtools": {"version": ["samtools 1.21"]},
        "bcftools": {"version": ["bcftools 1.21"]},
        "medaka": {"version": ["medaka 1.8.0"]},
        "nextclade": {"data": [], "version": nc_ver, "errors": []},
        "nextclade_substitutions": {"data": [], "version": nc_ver},
        "nextclade_deletions": {"data": [], "version": nc_ver},
        "nextclade_insertions": {"data": [], "version": nc_ver},
        "nextclade_missing": {"data": [], "version": nc_ver},
        "nextclade_aaSubstitutions": {"data": [], "version": nc_ver},
        "nextclade_aaDeletions": {"data": [], "version": nc_ver},
        "nextclade_aaInsertions": {"data": [], "version": nc_ver},
        "pangolin": {"data": [], "version": V_PANGOLIN},
    }


def results_stub_short_read():
    nc_ver = [V_NEXTCLADE]
    return {
        "fastqc": {"version": [fastqc_ver], "data": {}},
        "bwa": {"version": ["skipped_for_nk"]},
        "samtools": {"version": ["samtools 1.21"]},
        "ivar": {"version": ["skipped_for_nk"]},
        "nextclade": {"data": [], "version": nc_ver, "errors": []},
        "nextclade_substitutions": {"data": [], "version": nc_ver},
        "nextclade_deletions": {"data": [], "version": nc_ver},
        "nextclade_insertions": {"data": [], "version": nc_ver},
        "nextclade_missing": {"data": [], "version": nc_ver},
        "nextclade_aaSubstitutions": {"data": [], "version": nc_ver},
        "nextclade_aaDeletions": {"data": [], "version": nc_ver},
        "nextclade_aaInsertions": {"data": [], "version": nc_ver},
        "pangolin": {"data": [], "version": V_PANGOLIN},
    }


if platform == "nanopore":
    results = results_stub_nanopore()
else:
    results = results_stub_short_read()

results["nk_evaluation"] = {
    "version": ["nk_detection_v1.0"],
    "data": {
        "sample_id": prefix,
        "status": status,
        "message": message,
        "aligned_reads": aligned_count,
        "total_reads": total_count,
        "alignment_rate": align_rate,
        "evaluation_date": datetime.now().isoformat(),
    },
}

report = {
    "sample_name": prefix,
    "run_name": "",
    "pipeline": "PHAS-Viruses",
    "pipeline_version": "1.2.3",
    "platform": platform,
    "target": pathogen,
    "sample_type": "NEGATIVE_CONTROL",
    "primary_result": "Not available",
    "secondary_result": f"NEGATIVE_CONTROL - {status} ({message})",
    "qc": {"sqs": 0.0, "lqs": 0.0},
    "results": results,
    "extra": {},
    "trace": {},
    "schema_version": "1.0.0",
}

with open(f"{prefix}_NK_results.json", "w") as f:
    json.dump(report, f, indent=2)

# HTML report (same content as prior bash template; built in Python for consistency with flu NK)
al_badge = "badge-pass" if aligned_count <= 100 else "badge-fail"
al_text = "Expected" if aligned_count <= 100 else "Contamination"
ar_badge = "badge-pass" if align_rate < 5.0 else "badge-fail"
ar_text = "Low" if align_rate < 5.0 else "High"
if status == "PASS":
    interp = "✅ This negative control shows no significant SARS-CoV-2 contamination."
elif status == "WARNING":
    interp = "⚠️ Low-level alignment detected. Review may be needed."
else:
    interp = "🚫 Significant SARS-CoV-2 contamination detected. Control failed."

html_template = """<!DOCTYPE html>
<html>
<head>
    <title>NK Report - {prefix}</title>
    <meta charset="UTF-8">
    <style>
        body {{
            font-family: 'Segoe UI', Tahoma, Geneva, Verdana, sans-serif;
            margin: 0;
            padding: 20px;
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            min-height: 100vh;
        }}
        .container {{
            max-width: 1000px;
            margin: 0 auto;
            background: white;
            padding: 0;
            border-radius: 12px;
            box-shadow: 0 10px 40px rgba(0,0,0,0.3);
            overflow: hidden;
        }}
        .header {{
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            color: white;
            padding: 40px;
        }}
        .header h1 {{ margin: 0; font-size: 42px; font-weight: 300; }}
        .header p {{ margin: 10px 0 0 0; opacity: 0.95; }}
        .content {{ padding: 40px; }}
        .status-box {{
            padding: 30px;
            border-radius: 12px;
            margin: 0 0 40px 0;
            text-align: center;
            border: 3px solid;
        }}
        .status-PASS {{
            background: linear-gradient(135deg, #d4edda 0%, #c3e6cb 100%);
            border-color: #28a745;
            color: #155724;
        }}
        .status-WARNING {{
            background: linear-gradient(135deg, #fff3cd 0%, #ffeaa7 100%);
            border-color: #ffc107;
            color: #856404;
        }}
        .status-CONTAMINATED {{
            background: linear-gradient(135deg, #f8d7da 0%, #f5c6cb 100%);
            border-color: #dc3545;
            color: #721c24;
        }}
        .status-box h2 {{ margin: 0 0 15px 0; font-size: 48px; }}
        .status-box p {{ margin: 0; font-size: 20px; }}
        table {{
            width: 100%;
            border-collapse: collapse;
            margin: 20px 0;
            box-shadow: 0 2px 8px rgba(0,0,0,0.1);
        }}
        th, td {{
            padding: 16px;
            text-align: left;
            border-bottom: 1px solid #e0e0e0;
        }}
        th {{
            background: linear-gradient(135deg, #667eea 0%, #764ba2 100%);
            color: white;
            font-weight: 600;
        }}
        .metric {{ font-weight: 600; color: #667eea; }}
        .badge {{
            display: inline-block;
            padding: 4px 12px;
            border-radius: 12px;
            font-size: 12px;
            font-weight: 600;
        }}
        .badge-pass {{ background-color: #28a745; color: white; }}
        .badge-fail {{ background-color: #dc3545; color: white; }}
        .footer {{
            margin-top: 40px;
            padding: 30px 40px;
            background-color: #f8f9fa;
            color: #666;
            font-size: 14px;
        }}
    </style>
</head>
<body>
    <div class="container">
        <div class="header">
            <h1>🧪 Negative Control Report</h1>
            <p><strong>Sample:</strong> {prefix} | <strong>Platform:</strong> {platform} | <strong>Target:</strong> SARS-CoV-2</p>
        </div>
        <div class="content">
            <div class="status-box status-{status}">
                <h2>{status_emoji} {status}</h2>
                <p>{message}</p>
            </div>
            <h3 style="color: #667eea; border-bottom: 2px solid #667eea; padding-bottom: 10px;">📊 Alignment Metrics</h3>
            <table>
                <tr><th>Metric</th><th>Value</th><th>Assessment</th></tr>
                <tr>
                    <td class="metric">Aligned Reads</td>
                    <td><strong>{aligned_count}</strong></td>
                    <td><span class="badge {al_badge}">{al_text}</span></td>
                </tr>
                <tr>
                    <td class="metric">Total Reads</td>
                    <td><strong>{total_count}</strong></td>
                    <td>-</td>
                </tr>
                <tr>
                    <td class="metric">Alignment Rate</td>
                    <td><strong>{align_rate}%</strong></td>
                    <td><span class="badge {ar_badge}">{ar_text}</span></td>
                </tr>
            </table>
            <div style="background: #e7f3ff; padding: 20px; border-radius: 8px; border-left: 4px solid #667eea; margin-top: 20px;">
                <strong>Interpretation:</strong><br>
                {interp}
            </div>
        </div>
        <div class="footer">
            <p><strong>Pipeline:</strong> PHAS-Viruses v1.0.0 | <strong>Evaluation Module:</strong> nk_detection_v1.0</p>
            <p><strong>FastQC Version:</strong> {fastqc_ver}</p>
            <p><em>This report was automatically generated for negative control quality assessment.</em></p>
        </div>
    </div>
</body>
</html>"""

html = html_template.format(
    prefix=prefix,
    platform=platform,
    status=status,
    status_emoji=status_emoji,
    message=message,
    aligned_count=aligned_count,
    total_count=total_count,
    align_rate=align_rate,
    al_badge=al_badge,
    al_text=al_text,
    ar_badge=ar_badge,
    ar_text=ar_text,
    interp=interp,
    fastqc_ver=fastqc_ver,
)

with open(f"{prefix}_NK_report.html", "w") as f:
    f.write(html)

print(f"✅ NK evaluation complete for {prefix}: {status}")
print(f"   Aligned reads: {aligned_count} / {total_count} ({align_rate}%)")
        '''
}