/*
PIPELINE SPECIFIC MODULES

Needs implementation of:
- primary_result
- secondary_result
- lqs
- sqs
- process_extra

Implement here any process that requires reformatting or parsing of the json results 
from the previous steps.

*/

/* primary_result: Gets primary result

input:
    tuple: sample prefix, path to reads
output:
    tuple: sample prefix, value in stdout
*/
process primary_result {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
        import json
        import os
        import re
        import sys
        import pandas as pd

        infile = "${results}"

        try:
            check_file = os.path.getsize(infile)
            if(check_file == 0):
                print("Not available.", end="")
                quit()
        except Exception as e:
            print("Not available.", end="")
            quit()

        with open(infile, 'r') as infile:
            json_data = json.load(infile)
        
        try:
            clade = json_data["nextclade"]["data"]
            print(st, end="")
        except Exception as e:
            print("Not available.", end="")
        
        """

}

/* secondary_result: Gets secondary result

input:
    tuple: sample prefix, path to reads
output:
    tuple: sample prefix, value in stdout
*/
/*
process secondary_result {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
        import json
        import os
        import sys
        import pandas as pd

        infile = "${results}/${prefix}_amr.tsv"
        try:
            df = pd.read_csv(infile, sep='\\t')

            class_list = [x.strip() for x in df.Class.dropna().unique()]
            class_list = ','.join(class_list)
            class_list = class_list.replace("\\n", "")
            print(class_list, end="")
        except Exception as e:
            print("Not available.", end="")
        """
}
*/

/* lqs: calculates the Library Quality Score

input:
    tuple: sample prefix, path to QUAST output, path to BUSCO output
output:
    tuple: sample prefix, value in stdout
*/
process lqs {
    container "marcelapereira/bfx-r-tidyverse:4.4.0"
    input:
        tuple val(prefix), path(coverage) 
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/local/bin/Rscript

        cov_data <- read.table("${coverage}", col.names = c("name", "position", "depth"))
        coverage <- 0

        if(nrow(cov_data) > 0) {
            coverage <- nrow(cov_data[cov_data\$depth>10,]) / nrow(cov_data) * 100 
        }
        write(coverage, stdout())
        #fileConn<-file("${prefix}_lqs.txt")
        #writeLines(as.character(coverage), fileConn)
        #close(fileConn)
        """
}

/* sqs: calculates the Sequencing Quality Score

input:
    tuple: sample prefix, path to fastqc files
output:
    tuple: sample prefix, value in stdout
*/
process sqs {
    container "python:3.11"
    input:
        tuple val(prefix), path(reads)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/python3
    import os
    import sys
    import zipfile
    def calculate_sqs_int(flzip):
        try: 
            archive = zipfile.ZipFile(flzip, 'r')
            lns = archive.open(os.path.basename(flzip).replace(".zip","") + '/fastqc_data.txt').readlines()
            for i in range(0,len(lns)):
                if lns[i].decode().startswith(">>Per sequence quality scores"):
                    idxStart = i + 2
                    break         
            idxEnd = lns[idxStart:].index(">>END_MODULE\\n".encode("UTF-8")) + idxStart
            lns = lns[idxStart:idxEnd]
            ctTot = ctQ20 = 1
            for i in range(1,len(lns)):
                [qual,count] = lns[i].decode()[:-1].split("\t")
                ctTot += float(count)
                if int(qual) > 20:
                    ctQ20 += float(count)
            sqs = 100 * ctQ20/ctTot
            return(sqs)
        except Exception as e: 
            print(e)
            print("SQS ERROR: "+flzip)
            return(0)

    res = 0
    res1 = None
    res2 = None

    file1 = "${reads[0]}"
    file2 = "${reads[1]}"

    if os.path.exists(file1):
        res1 = calculate_sqs_int(file1)

    if os.path.exists(file2):
        res2 = calculate_sqs_int(file2)

    if res1 is not None and res2 is not None:
        res = (res1 + res2)/2
    elif res1 is not None and res2 is None:
        res = res1

    #with open("${prefix}_sqs.txt", 'w') as f:
    #    f.write(str(res))
    #print(str(res), file=sys.stdout)
    print(str(res), end="")

        """
}

/* nextclade_parser: reformat bakta results

input:
    tuple: sample prefix, path to nextclade json
output:
    tuple: sample prefix, path to parsed nextclade json
*/
process nextclade_parser {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json), path(version)
    output:
        tuple val(prefix), path("${prefix}_nextclade_parsed.json"), emit: json
    script:
        """
        #!/usr/bin/env python
import os
import json

# Read raw nextclade output directly
with open("${json}", "r") as infile:
    raw = json.load(infile)

# Read version
try:
    with open("${version}", "r") as infile:
        version_list = [x.strip() for x in infile.readlines()]
except Exception as e:
    print(str(e))
    version_list = [""]

# Raw nextclade schema 3.0.0 has results as a list under "results"
results = raw.get("results", [])
if not results:
    print("No results found")
    rec = {}
else:
    rec = results[0]

seqName = rec.get("seqName", "")
refName = rec.get("refName", "")
qc = rec.get("qc", {})
nuc_comp = rec.get("nucleotideComposition", {})

ca = rec.get("customNodeAttributes", [])
if isinstance(ca, list) and len(ca) > 0:
    custom_attrs = ca[0]
elif isinstance(ca, dict):
    custom_attrs = ca
else:
    custom_attrs = {}

nextclade_flat = [{
    "index":                        rec.get("index"),
    "seqName":                      seqName,
    "refName":                      refName,
    "clade":                        rec.get("clade"),
    "Nextclade_pango":              rec.get("Nextclade_pango"),
    "clade_display":                rec.get("clade_display"),
    "clade_nextstrain":             rec.get("clade_nextstrain"),
    "clade_who":                    rec.get("clade_who"),
    "partiallyAliased":             rec.get("partiallyAliased"),
    "alignmentScore":               rec.get("alignmentScore"),
    "coverage":                     rec.get("coverage"),
    "divergence":                   rec.get("divergence"),
    "isReverseComplement":          rec.get("isReverseComplement"),
    "nearestNodeId":                rec.get("nearestNodeId"),
    "nearestNodeName":              rec.get("nearestNodeName"),
    "totalSubstitutions":           rec.get("totalSubstitutions"),
    "totalDeletions":               rec.get("totalDeletions"),
    "totalInsertions":              rec.get("totalInsertions"),
    "totalMissing":                 rec.get("totalMissing"),
    "totalNonACGTNs":               rec.get("totalNonACGTNs"),
    "totalFrameShifts":             rec.get("totalFrameShifts"),
    "totalAminoacidSubstitutions":  rec.get("totalAminoacidSubstitutions"),
    "totalAminoacidDeletions":      rec.get("totalAminoacidDeletions"),
    "totalAminoacidInsertions":     rec.get("totalAminoacidInsertions"),
    "totalUnknownAa":               rec.get("totalUnknownAa"),
    "totalPcrPrimerChanges":        rec.get("totalPcrPrimerChanges"),
    "schemaVersion":                rec.get("schemaVersion"),
    "nextcladeAlgoVersion":         rec.get("nextcladeAlgoVersion"),
    "createdAt":                    rec.get("createdAt"),
    "qc_overallScore":              qc.get("overallScore"),
    "qc_overallStatus":             qc.get("overallStatus"),
    "nucComp_A":                    nuc_comp.get("A"),
    "nucComp_T":                    nuc_comp.get("T"),
    "nucComp_C":                    nuc_comp.get("C"),
    "nucComp_G":                    nuc_comp.get("G"),
}]
for k, v in custom_attrs.items():
    nextclade_flat[0][f"customAttr_{k}"] = v

def flat_items(items, seqName, refName):
    result = []
    for item in items:
        item["seqName"] = seqName
        item["refName"] = refName
        result.append(item)
    return result

def flat_range_items(items, seqName, refName):
    result = []
    for item in items:
        r = item.get("range", {})
        result.append({
            "seqName":   seqName,
            "refName":   refName,
            "begin":     r.get("begin"),
            "end":       r.get("end"),
            "character": item.get("character"),
        })
    return result

core = {
    "nextclade":                {"data": nextclade_flat,                                              "version": version_list, "errors": raw.get("errors", [])},
    "nextclade_substitutions":  {"data": flat_items(rec.get("substitutions", []),  seqName, refName), "version": version_list},
    "nextclade_deletions":      {"data": flat_range_items(rec.get("deletions", []),seqName, refName), "version": version_list},
    "nextclade_insertions":     {"data": flat_items(rec.get("insertions", []),     seqName, refName), "version": version_list},
    "nextclade_missing":        {"data": flat_range_items(rec.get("missing", []),  seqName, refName), "version": version_list},
    "nextclade_aaSubstitutions":{"data": flat_items(rec.get("aaSubstitutions", []),seqName, refName), "version": version_list},
    "nextclade_aaDeletions":    {"data": flat_items(rec.get("aaDeletions", []),    seqName, refName), "version": version_list},
    "nextclade_aaInsertions":   {"data": flat_items(rec.get("aaInsertions", []),   seqName, refName), "version": version_list},
}

with open("${prefix}_nextclade_parsed.json", "w") as outfile:
    json.dump(core, outfile, indent=2)

print("Done!")
"""
}


/* 3: merge jsons together
/* nextclade_parser_irma: Parse large JSON files from nextclade_irma efficiently

input:
    tuple: sample prefix, path to nextclade json files
    val: pathogen
output:
    tuple: sample prefix, path to parsed nextclade json
*/
process nextclade_parser_irma {
    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(sample_id), path(jsons), path(version)  // add version here
        val(pathogen)
    output:
        tuple val(sample_id), path("${sample_id}_nextclade_allsegments.json"), emit: json

    script:
    """
    #!/usr/bin/env python
import json
import sys
from pathlib import Path

def get_best_result(json_file):
    print(f"Processing: {json_file}")
    try:
        with open(json_file, "r") as infile:
            nextclade_data = json.load(infile)

        results = nextclade_data.get("results", [])
        if not results:
            print(f"No results found in {json_file}")
            return None

        # Keep only the result with the highest alignmentScore
        best = max(results, key=lambda x: x.get("alignmentScore", 0))

        # Extract segment name from filename
        stem = Path(json_file).stem
        parts = stem.split("_nextclade")[0]
        segment = "_".join(parts.split("_")[-2:])
        best["segment"] = segment

        print(f"Best alignmentScore for {segment}: {best.get('alignmentScore', 0)}")
        return best

    except Exception as e:
        print(f"Error processing {json_file}: {e}")
        return None

def extract_scalar_fields(rec):
    # Extract customNodeAttributes - it is a list with one dict
    ca = rec.get("customNodeAttributes", [])
    if isinstance(ca, list) and len(ca) > 0:
        custom_attrs = ca[0]
    elif isinstance(ca, dict):
        custom_attrs = ca
    else:
        custom_attrs = {}

    # Extract nucleotideComposition
    nuc_comp = rec.get("nucleotideComposition", {})

    # Extract qc scalar fields
    qc = rec.get("qc", {})

    scalar = {
        "index":                         rec.get("index"),
        "seqName":                       rec.get("seqName"),
        "refName":                       rec.get("refName"),
        "segment":                       rec.get("segment"),
        "clade":                         rec.get("clade"),
        "alignmentScore":                rec.get("alignmentScore"),
        "coverage":                      rec.get("coverage"),
        "divergence":                    rec.get("divergence"),
        "isReverseComplement":           rec.get("isReverseComplement"),
        "nearestNodeId":                 rec.get("nearestNodeId"),
        "nearestNodeName":               rec.get("nearestNodeName"),
        "totalSubstitutions":            rec.get("totalSubstitutions"),
        "totalDeletions":                rec.get("totalDeletions"),
        "totalInsertions":               rec.get("totalInsertions"),
        "totalMissing":                  rec.get("totalMissing"),
        "totalNonACGTNs":                rec.get("totalNonACGTNs"),
        "totalFrameShifts":              rec.get("totalFrameShifts"),
        "totalAminoacidSubstitutions":   rec.get("totalAminoacidSubstitutions"),
        "totalAminoacidDeletions":       rec.get("totalAminoacidDeletions"),
        "totalAminoacidInsertions":      rec.get("totalAminoacidInsertions"),
        "totalUnknownAa":                rec.get("totalUnknownAa"),
        "totalPcrPrimerChanges":         rec.get("totalPcrPrimerChanges"),
        "schemaVersion":                 rec.get("schemaVersion"),
        "nextcladeAlgoVersion":          rec.get("nextcladeAlgoVersion"),
        "createdAt":                     rec.get("createdAt"),
        "qc_overallScore":               qc.get("overallScore"),
        "qc_overallStatus":              qc.get("overallStatus"),
        "nucComp_A":                     nuc_comp.get("A"),
        "nucComp_T":                     nuc_comp.get("T"),
        "nucComp_C":                     nuc_comp.get("C"),
        "nucComp_G":                     nuc_comp.get("G"),
    }

    # Add any customNodeAttributes fields dynamically
    for k, v in custom_attrs.items():
        scalar[f"customAttr_{k}"] = v

    return scalar

def extract_subtable(records_list, seqName, refName, segment):
    # Add linking columns to each record
    result = []
    for rec in records_list:
        rec["seqName"] = seqName
        rec["refName"] = refName
        rec["segment"] = segment
        result.append(rec)
    return result

# Read version file
try:
    with open("${version}", "r") as infile:
        version_list = [x.strip() for x in infile.readlines()]
except Exception as e:
    print(str(e))
    version_list = [""]

# Process all segment JSONs
data = "${jsons}".split()

nextclade_flat = []
nextclade_substitutions = []
nextclade_deletions = []
nextclade_insertions = []
nextclade_missing = []
nextclade_aaSubstitutions = []
nextclade_aaDeletions = []
nextclade_aaInsertions = []

for json_file in data:
    if not json_file or not json_file.strip():
        continue

    best = get_best_result(json_file)
    if best is None:
        continue

    seqName = best.get("seqName", "")
    refName = best.get("refName", "")
    segment = best.get("segment", "")

    # Flat scalar record
    nextclade_flat.append(extract_scalar_fields(best))

    # Sub-tables — each item gets seqName + refName + segment as linking keys
    nextclade_substitutions.extend(extract_subtable(best.get("substitutions", []), seqName, refName, segment))
    nextclade_deletions.extend(extract_subtable(best.get("deletions", []), seqName, refName, segment))
    nextclade_insertions.extend(extract_subtable(best.get("insertions", []), seqName, refName, segment))
    nextclade_missing.extend(extract_subtable(best.get("missing", []), seqName, refName, segment))
    nextclade_aaSubstitutions.extend(extract_subtable(best.get("aaSubstitutions", []), seqName, refName, segment))
    nextclade_aaDeletions.extend(extract_subtable(best.get("aaDeletions", []), seqName, refName, segment))
    nextclade_aaInsertions.extend(extract_subtable(best.get("aaInsertions", []), seqName, refName, segment))

# Build final core output - same pattern as process_irma_tables2json
core = {
    "nextclade_influensa":                {"data": nextclade_flat,           "version": version_list},
    "nextclade_influensa_substitutions":  {"data": nextclade_substitutions,  "version": version_list},
    "nextclade_influensa_deletions":      {"data": nextclade_deletions,       "version": version_list},
    "nextclade_influensa_insertions":     {"data": nextclade_insertions,      "version": version_list},
    "nextclade_influensa_missing":        {"data": nextclade_missing,         "version": version_list},
    "nextclade_influensa_aaSubstitutions":{"data": nextclade_aaSubstitutions, "version": version_list},
    "nextclade_influensa_aaDeletions":    {"data": nextclade_aaDeletions,     "version": version_list},
    "nextclade_influensa_aaInsertions":   {"data": nextclade_aaInsertions,    "version": version_list},
}

with open("${sample_id}_nextclade_allsegments.json", "w") as outfile:
    json.dump(core, outfile, indent=2)

print("Done!")
"""
}

/* process_extra: Process extra data

input:
    tuple: sample prefix, path to extra data, path to fastqc json
output:
    tuple: sample prefix, path to extra json file
*/
process process_extra {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(coverage), path(fastqc_json)
    output:
        tuple val(prefix), path("${prefix}_extra.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import json
        import os
        import re
        import sys
        import pandas as pd

        cov_file = "${coverage}"
        fqc_file = "${fastqc_json}"

        extra_data = {
            "coverage": cov_file,
            "fastqc": fqc_file
        }

        output_extra = {}

        for key, value in extra_data.items():
            try:
                check_file = os.path.getsize(value)
                if(check_file > 0):
                    with open(value, 'r') as ifile:
                        output_extra.update(json.load(ifile))
            except Exception as e:
                pass

        # output file
        with open("${prefix}_extra.json", 'w') as outfile:
            json.dump(output_extra, outfile, indent=2)
        """
}

process sars_cov_2_results {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results) 
        val(result_type)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
        import json
        import os
        import re
        import sys
        import pandas as pd

        infile = "${results}"
        result_type = "${result_type}"

        try:
            check_file = os.path.getsize(infile)
            if(check_file == 0):
                print("Not available.", end="")
                quit()
        except Exception as e:
            print("Not available.", end="")
            quit()

        with open(infile, 'r') as ifile:
            json_data = json.load(ifile)
        
        #print(json_data, end="")
        try:
            if result_type == "primary":
                clade = json_data["nextclade"]["data"]["results"][0]["clade"]
            elif result_type == "secondary":
                clade = json_data["nextclade"]["data"]["results"][0]["customNodeAttributes"]["Nextclade_pango"]
            else:
                clade = "Not available."
            print(clade, end="")

        except Exception as e:
            #print(str(e))
            print("Not available.", end="")
        
        """

}

/* flu_results: Process flu results for primary and secondary results

input:
    tuple: sample prefix, path to extra data, path to fastqc json
output:
    tuple: sample prefix, path to extra json file
*/
process flu_results {
    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results) 
        val(result_type)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
    import json
    import os
    import re
    import sys
    prefix = "${prefix}"
    infile = "${results}"
    result_type = "${result_type}"

    with open(infile, 'r') as ifile:
        json_data = json.load(ifile)
        

    #secondary result
    # Filter for "ha" and "na" keys

    ha = {key: value for key, value in json_data["nextclade"]["data"].items() if "ha" in key}
    na = {key: value for key, value in json_data["nextclade"]["data"].items() if "na" in key}

    # Extract the first matching key, if exists
    ha_keys = [key for key in ha] if ha else ["No_H_detected"]
    na_keys = [key for key in na] if na else ["No_N_detected"]

    # get primary results
    ha_res = [re.sub(rf"({re.escape(prefix)}|_ha_|_nextclade)", "", key) for key in ha_keys]
    na_res = [re.sub(rf"({re.escape(prefix)}|_na_|_nextclade)", "", key) for key in na_keys]
    primary_result = f"{ha_res[0]}{na_res[0]}"

    # Set default values in case no "ha" or "na" keys are found
    ha_clade = ha.get(ha_keys[0], {}).get("clade", "No_clade_detected") if ha_keys else "No_subclade_detected"
    na_clade = na.get(na_keys[0], {}).get("clade", "No_clade_detected") if na_keys else "No_subclade_detected"

    # Final result string
    secondary_result = f"{ha_res[0]}: {ha_clade}; {na_res[0]}: {na_clade}"

    if result_type == "primary":
        print(primary_result, end="")
    elif result_type == "secondary":
        print(secondary_result, end="")
            
        """

}


/* flu_results: Process flu results for primary and secondary results

input:
    tuple: sample prefix, path to extra data, path to fastqc json
output:
    tuple: sample prefix, path to extra json file
*/
process flu_segment_typer {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
        import re
        import os

        input_folder = "${results}"
        # Input string
        input_str = input_folder.split()

        input_str = str(input_str)

        # Check for Influenza A
        ha_match = re.findall(r"A_HA_H(\\d+)", input_str)
        na_match = re.findall(r"A_NA_N(\\d+)", input_str)

        # Check for Influenza B
        b_ha_match = re.search(r"B_HA", input_str)
        b_na_match = re.search(r"B_NA", input_str)

        # Determine type
        if ha_match or na_match:
            # Influenza A
            if ha_match:
                ha = ''.join(f'H{n}' for n in ha_match)
            else:
                ha = "H?"

            if na_match:
                na = ''.join(f'N{n}' for n in na_match)
            else:
                na = "N?"

            result = f"{ha}{na}"
        elif b_ha_match or b_na_match:
            # Influenza B
            result = "B"
        else:
            # Unknown
            result = "H?N?"

        print(result, end="")
        """
}

/* flu_results: Process flu results for primary and secondary results

input:
    tuple: sample prefix, path to extra data, path to fastqc json
output:
    tuple: sample prefix, path to extra json file
*/
process primary_results_flu {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
        import re
        import os

        input_folder = "${results}"
        # Input string
        input_str = input_folder.split()

        input_str = str(input_str)

        # Check for Influenza A
        ha_match = re.search(r"A_HA_H(\\d+)", input_str)
        na_match = re.search(r"A_NA_N(\\d+)", input_str)

        # Check for Influenza B
        b_ha_match = re.search(r"B_HA", input_str)
        b_na_match = re.search(r"B_NA", input_str)

        # Determine type and format result
        if ha_match or na_match:
            # Influenza A
            if ha_match:
                ha_type = ha_match.group(1)
                ha = f"H{ha_type}"
            else:
                ha = "H?"

            if na_match:
                na_type = na_match.group(1)
                na = f"N{na_type}"
            else:
                na = "N?"

            result = f"{ha}{na}"
        elif b_ha_match or b_na_match:
            # Influenza B
            result = "B"
        else:
            # Unknown
            result = "H?N?"

        print(result, end="")

        """
}

process secondary_results_flu {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), stdout
    script:
        """
        #!/usr/bin/env python
        import os
        import json
        import pandas as pd

        file_na_ha = "${json}"
   
        
        results = []
        if(os.path.getsize(file_na_ha) > 0):
            with open(file_na_ha, 'r') as infile:
                nc = json.load(infile)

                for i in range(len(nc["nextclade_influensa"]["data"])):
                    nextclade_data = nc["nextclade_influensa"]["data"][i]

                    if "segment" in nextclade_data and len(nextclade_data["segment"]) > 0:
                        results.append(f"{nextclade_data['segment']}:{nextclade_data['clade']}")
                    else:
                        results.append(f"?:?")
        results = set(results)
        result2 = ' '.join(results)
        print(result2, end="")

        """
}

/* bcf_results: Process bcf consensus results 

input:
    tuple: sample prefix, path to extra data, 
output:
    tuple: sample prefix, path to extra json file
*/
process bcf_results {

    container "quay.io/biocontainers/pandas:1.5.2"
    input:
        tuple val(prefix), path(results), path(version)
    output:
        tuple val(prefix), path("bcftools_consensus.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import json
        import re

        with open("${results}", "r") as file:
            content = file.read().strip()

        applied_count = 0
        for line in content.splitlines():
            if "Applied" in line:
                match = re.search(r"\\d+", line)
                if match:
                    applied_count = int(match.group())
                break

        json_res = [{"applied_variants": applied_count}]

        try:
            with open("${version}", "r") as infile:
                version_list = [x.strip() for x in infile.readlines()]
        except Exception as es:
            print(str(es))
            version_list = [""]

        core = {"bcftools_ambigous_consensus": {"data": json_res, "version": version_list}}

        with open("bcftools_consensus.json", "w") as outfile:
            json.dump(core, outfile, indent=2)
        """
}

/* hostile_parser: unwrap hostile JSON array summary for downstream cleanup

input:
    tuple: sample prefix, path to hostile json
output:
    tuple: sample prefix, path to parsed hostile json
*/
process hostile_parser {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json)
    output:
        tuple val(prefix), path("${prefix}_hostile_parsed.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import json

        with open("${json}", 'r') as infile:
            data_json = json.load(infile)

        hostile_data = data_json["hostile"]["data"]
        if isinstance(hostile_data, list):
            hostile_data = hostile_data[0] if hostile_data else {}

        # Drop verbose absolute paths; keep summary metrics
        for key in [
            "fastq1_in_path",
            "fastq2_in_path",
            "fastq1_out_path",
            "fastq2_out_path",
        ]:
            if key in hostile_data:
                del hostile_data[key]

        data_json["hostile"]["data"] = hostile_data

        with open("${prefix}_hostile_parsed.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)
        """
}
