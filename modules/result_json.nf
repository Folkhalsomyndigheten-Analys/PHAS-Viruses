/* result_json: merges individual results and create a results json

input:
    tuple: 
        prefix, 
        list of result json files,
        target,
        primary_result,
        secondary_result,
        sqs,
        lqs,
        extra 
    str: path to core.json template
    str: sample name (if overriden by user)
    str: run name (if provided by user)
    str: platform
    str: pipeline name
    str: pipeline version
output:
    tuple: sample name, path to json file (.json)
*/
process result_json {
    container "python:3.10.13"
    input:
        tuple val(prefix), path(jsons), val(target), val(primary_result), val(secondary_result), 
            val(sqs), val(lqs), val(extra)
        path(template)
        val(sample_name)
        val(run_name)
        val(platform)
        val(pipeline_name)
        val(pipeline_version)
    output:
        tuple val(prefix), path("${prefix}_full_results.json"), emit: json
    script:
    """
#!/usr/bin/env python
import copy
import json
import sys
print(f"Python Version: {sys.version}")

# from nextflow the list of jsons come as a big string
# separated by spaces, we need to split each file into a list
jsons = "${jsons}".split(" ")
with open("${template}", 'r') as infile:
    core = json.load(infile) 

# Fill general data
core["sample_name"] = "${prefix}"
core["run_name"] = ""
if "${sample_name}" != "":
    core["sample_name"] = "${sample_name}"
if "${run_name}" != "":
    core["run_name"] = "${run_name}"
core["pipeline"] = "${pipeline_name}"
core["pipeline_version"] = "${pipeline_version}"
core["platform"] = "${platform}"
core["target"] = "${target}"
core["primary_result"] = "${primary_result}"
core["secondary_result"] = "${secondary_result}"
core["qc"]["sqs"] = float(${sqs})
core["qc"]["lqs"] = float(${lqs})

# Fill specific data
for json_file in jsons:
    with open(json_file, 'r') as infile:
        json_data = json.load(infile)
        if len(json_data) < 1:
            continue

        core["results"].update(json_data)


# Clean empty data or version fields from results
sub_json = copy.deepcopy(core["results"])
for k,v in sub_json.items():
    if "data" in v.keys() and len(v["data"]) == 0:
        del core["results"][k]["data"]
    if "version" in v.keys() and len(v["version"]) == 0:
        del core["results"][k]["version"]

# Loop again to clean empty results
# It can't be joined with the previous loop because
# the dictionary size changes

sub_json = copy.deepcopy(core["results"])
for k,v in sub_json.items():
    if len(v) == 0:
        del core["results"][k]

# Read extra and write to core
try:
    with open("${extra}", 'r') as infile:
        extra = json.load(infile)
        core["extra"] = extra
except:
    pass

# Write the final json

with open("${prefix}_full_results.json", 'w') as outfile:
    json.dump(core, outfile, indent=2)
    """
}


/* clean_json: standarizes json output by removing extra columns, 
               adding missing columns, and checking column types.

input:
    tuple: sample name, result json file
    path: valid columns json
output:
    tuple: sample name, process cleaned results.json
*/
process clean_json {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json)
        path(valid_columns_json)
    output:
        tuple val(prefix), path("${prefix}_results.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import os
        import json
        import copy
        import math

        def cleanup(data, columns):
            #removes extra columns, adds missing columns, checks column types
            
            data_new = copy.deepcopy(data)
            
            # remove extra columns
            for col in data.keys():
                if col not in columns.keys():
                    print("Removing column: " + col)
                    del data_new[col]

            for col, col_type in columns.items():
                # if columns are missing, add them
                if col not in data.keys():
                    print("Adding column: " + col)
                    data_new[col] = None

                # check column types and adjust
                if col_type == "int":
                    try:
                        data_new[col] = int(data_new[col])
                    except:
                        data_new[col] = None
                elif col_type == "float":
                    try:
                        data_new[col] = float(data_new[col])
                    except:
                        data_new[col] = None
                elif col_type == "bool":
                    if data_new[col] is None:
                        data_new_col = False
                    try:
                        data_new[col] = bool(data_new[col])
                    except:
                        data_new[col] = None
                elif col_type == "str":
                    if data_new[col] is None:
                        data_new[col] = ""
                        continue
                    try:
                        data_new[col] = str(data_new[col])
                    except:
                        data_new[col] = ""	
                elif col_type == "list":
                    if data_new[col] is None:
                        data_new[col] = []
                        continue

                    if not isinstance(data_new[col], list):
                        try:
                            data_new[col] = [data_new[col]]
                        except:
                            data_new[col] = []
                        
                elif col_type == "dict":
                    if data_new[col] is None:
                        data_new[col] = {}
                        continue
                        
                    if not isinstance(data_new[col], list):
                        try:
                            data_new[col] = dict(data_new[col])
                        except:
                            data_new[col] = []
                
            return data_new

        def clean_invalid(cur, old_value = "-", new_value = None):

            for key, value in cur.items():
                if isinstance(value, dict):
                    clean_invalid(value, old_value, new_value)
                else:
                    if isinstance(value, str):
                        if value == old_value:
                            print("REPLACING " + value)
                        cur[key] = new_value

        def replace_nan(obj):
            if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
                return None
            elif isinstance(obj, dict):
                return {k: replace_nan(v) for k, v in obj.items()}
            elif isinstance(obj, list):
                return [replace_nan(v) for v in obj]
            return obj

        # open json file
        with open("${json}", 'r') as infile:
            data_json = json.load(infile, parse_constant=lambda x: None)#To remove the NAN values

        # open valid columns json
        with open("${valid_columns_json}", 'r') as infile:
            cols_dict = json.load(infile)

        # Loop through results
        for key in data_json["results"].keys():
            # Skip if no data
            if "data" not in data_json["results"][key]:
                continue
            
            if key not in cols_dict.keys():
                continue

            if isinstance(data_json["results"][key]["data"], list):
                for i in range(len(data_json["results"][key]["data"])):
                    data_json["results"][key]["data"][i] = cleanup(data_json["results"][key]["data"][i], cols_dict[key])

            else:
                data_json["results"][key]["data"] = cleanup(data_json["results"][key]["data"], cols_dict[key])
        # Loop through results
        for key in data_json["results"].keys():
            # Skip if no data
            if "data" not in data_json["results"][key]:
                continue
            
            if key not in cols_dict.keys():
                continue

            if isinstance(data_json["results"][key]["data"], list):
                for i in range(len(data_json["results"][key]["data"])):
                    data_json["results"][key]["data"][i] = replace_nan(data_json["results"][key]["data"][i])

            else:
                data_json["results"][key]["data"] = replace_nan(data_json["results"][key]["data"])

        # write to file
        with open("${prefix}_results.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)

        """

}

/* clean_json_recursivly: standarizes json output by removing extra columns, 
               adding missing columns, and checking column types.
               Added recursive search for partial key matches. (e.g. for irma nextclade results)

input:
    tuple: sample name, result json file
    path: valid columns json
output:
    tuple: sample name, process cleaned results.json
*/
process clean_json_recursivly {
    container "quay.io/biocontainers/pandas:1.5.2"

    input:
        tuple val(prefix), path(json)
        path(valid_columns_json)
    output:
        tuple val(prefix), path("${prefix}_results.json"), emit: json
    script:
        """
        #!/usr/bin/env python
        import os
        import json
        import copy
        import math

        def cleanup(data, columns):
            if not isinstance(data, dict):
                return data  # Return as-is if not a dictionary
            
            data_new = copy.deepcopy(data)
            
            for col in list(data.keys()):
                if col not in columns:
                    print(f"Removing column: {col}")
                    del data_new[col]

            for col, col_type in columns.items():
                if not isinstance(col_type, dict) and not isinstance(col_type, str):
                    print(f"Skipping unexpected column type for {col}: {type(col_type)}")
                    continue

                if col not in data:
                    print(f"Adding column: {col}")
                    data_new[col] = None

                try:
                    if col_type == "int":
                        data_new[col] = int(data_new[col]) if isinstance(data_new[col], (int, float, str)) and data_new[col] is not None else None
                    elif col_type == "float":
                        value = float(data_new[col]) if isinstance(data_new[col], (int, float, str)) and data_new[col] is not None else None
                        data_new[col] = None if value is None or math.isnan(value) or math.isinf(value) else value
                    elif col_type == "bool":
                        data_new[col] = bool(data_new[col]) if isinstance(data_new[col], (int, float, str)) and data_new[col] is not None else False
                    elif col_type == "str":
                        data_new[col] = str(data_new[col]) if data_new[col] is not None else ""
                    elif col_type == "list":
                        data_new[col] = data_new[col] if isinstance(data_new[col], list) else [data_new[col]] if data_new[col] is not None else []
                    elif col_type == "dict":
                        data_new[col] = data_new[col] if isinstance(data_new[col], dict) else {} if data_new[col] is None else dict(data_new[col])
                except:
                    data_new[col] = None if col_type in ["int", "float", "bool"] else [] if col_type == "list" else {} if col_type == "dict" else ""
            
            return data_new

        def replace_nan(obj):
            if isinstance(obj, float) and (math.isnan(obj) or math.isinf(obj)):
                return None
            elif isinstance(obj, dict):
                return {k: replace_nan(v) for k, v in obj.items()}
            elif isinstance(obj, list):
                return [replace_nan(v) for v in obj]
            return obj

        with open("${json}", 'r') as infile:
            data_json = json.load(infile)

        with open("${valid_columns_json}", 'r') as infile:
            cols_dict = json.load(infile)

        for key in data_json["results"].keys():
            if "data" not in data_json["results"][key]:
                continue
            if key not in cols_dict.keys():
                continue

            if key == "nextclade":
                if isinstance(data_json["results"][key]["data"], list):
                    for i in range(len(data_json["results"][key]["data"])):
                        data_json["results"][key]["data"][i] = cleanup(data_json["results"][key]["data"][i], cols_dict[key])
            elif isinstance(data_json["results"][key]["data"], list):
                for i in range(len(data_json["results"][key]["data"])):
                    data_json["results"][key]["data"][i] = cleanup(data_json["results"][key]["data"][i], cols_dict[key])
            else:
                data_json["results"][key]["data"] = cleanup(data_json["results"][key]["data"], cols_dict[key])

        # Replace NaN, Infinity, and -Infinity before writing JSON
        data_json = replace_nan(data_json)

        with open("${prefix}_results.json", 'w') as outfile:
            json.dump(data_json, outfile, indent=2)
        """
}
