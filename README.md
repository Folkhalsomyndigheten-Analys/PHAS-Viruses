# PHAS-Viruses
_**nextflow pipeline for the analysis of viral genomes**_

## Table of contents
- [Introduction](#introduction)
- [Pipeline summary](#pipeline-summary)
- [Quick start](#quick-start)
- [Prerequisites](#prerequisites)
- [Usage](#usage)
   - [Configuration](#configuration)
   - [Input](#input)
   - [Running the pipeline](#running-the-pipeline)
   - [Negative control samples (`nk_sample`)](#negative-control-samples-nk_sample)
   - [Output](#output)
   - [Parameters](#parameters)
   - [Core Nextflow arguments](#core-nextflow-arguments)
- [Contact](#contact)
- [Contributing](#contributing)
- [License](#license)

## Introduction
**PHAS-Viruses** is a bioinformatics pipeline processing NGS sequencing data from viral samples. It supports short reads data from Illumina and Ion Torrent, as well as long reads data from Nanopore. Briefly, it performs read quality control, primer trimming, assembly or consensus generation and, in the case of SARS-CoV-2 samples, clade and phylogenetic assignment ([Nextclade][] and [Pangolin][], respectively). It also can process Influeza samples using an adapted version of Nextclade and [Irma][] for the phylogenetic assignment. Results are summarized in a `results.json` file and in a report (`virus_report.html`, see [Pipeline Summary](#pipeline-summary) for details).

The pipeline is built using [Nextflow][] with [DSL 2 syntax][dsl2] allowing for a modular workflow. It uses [Docker][] containers for each process/module which makes it easier to update software dependencies. It also makes it easier to
modify existing, or incorporate new modules.

[Back to top](#)

## Pipeline summary
<img src="pipeline_overview_metro.svg" alt="pipeline overview" width="1200"/>

_Figure 1 Pipeline overview_

The pipeline is composed of the following steps:

1. ##### **Read QC**
   a. Quality control of raw sequence data ([FastQC][fastqc])   

   b. Trim adapter and bad quality sequences ([fastp][] for Illumina and Ion    data, [Fastplong][] for Nanopore data)   

   c. Filter reads for host contamination ([Hostile][]; optional via [`--hostile_db`](#hostiledb))   

2. ##### **Create consensus sequence (alternatively assembly)**
   - If [`--mode assembly`](#mode) is specified, the pipeline will generate an assembly ([SPAdes][] for Illumina and Ion data, and [Flye][] for Nanopore data). **Note that if running with this option the pipeline will stop at this step.**
   - If [`--mode consensus`](#mode) is specified, the pipeline will
      1. **Align the reads** ([BWA `mem`][bwa-mem] for Illumina and Ion data, and [Minimap2][] for Nanopore) in case of SARS-CoV-2 or [Irma][] in case of Influenza.
      2. **Trim the primers** ([iVar `trim`][ivar-trim]) in case of SARS-CoV-2.
      3. **Generate a consensus sequence** using the reads and the specified reference genome ([Samtools `mpileup`][mpileup] for Illumina and Ion data, and [Medaka `consensus`][Medaka] for Nanopore), or [Irma][] for Influenza.

   Default and recommended, value is [`--mode consensus`](#mode).

3. ##### **Depth calculation**
   Coverage of the consensus sequence is calculated using [Samtools `depth`][depth].

4. ##### **Classification**
   If [`--pathogen "SARS-CoV-2"`](#pathogen). Clade and phylogeny will be determined with [Nextclade][] and [Pangolin][], respectively.
   If [`--pathogen "flu"`](#pathogen) clade and phylogeny will be determined with [Nextclade][] tailored for irma output data.

5. ##### **Summarize results**
   Results and data are summarized in a [`sampleID_results.json` file](#output) and a [`sampleID_virus_report.html` file](#output).

6. ##### **Quality scores**
   Two quality scores are calculated (only `SQS` with [`--mode assembly`](#mode)):
   - `SQS` - Sequencing Quality Score is calculated as the percentage of reads with a quality score of 20 (Q20).
   - `LQS` - Library Quality Score is calculated as the percentage of bases with at least 10x coverage.

[Back to top](#)

## Quick start
1. Make sure the system has the specified [prerequisites](#prerequisites).
2. Clone or download this repository.
3. [Create a `.config` file](#configuration) with paths to the required databases,
   references, and any other run settings.
4. Run the pipeline with a single command:
   ```groovy
   nextflow run main.nf \
      -profile prod \
      -c path_to/config_file.config \
      --platform "ion" \      // specify if "ion", "illumina" or "nanopore"
      --pathogen ""  \        // specify if "flu" or "SARS-CoV-2"
      --mode " " \            // specify if "assembly" or "consensus"
      --worflow_type " " \    // specify if "assembly" or "wgs"
      --input "path_to/reads.fastq" \
      --primers "path_to/primers.bed" \
      --reference_genome "path_to/reference.fasta" \
      --reference_annotation "path_to/annotated_reference.bed" // only appliable if running "SARS-CoV-2"
      --irma_setting "path_to/irma_settings.sh"    // only appliable if running "flu" pay attetion to select the correct one if running ion/illumina or nanopore
   ```
   Results will be written to a `results` folder, unless [`--output`](#output-1) is specified.

[Back to top](#)

## Prerequisites
The pipeline requires a Linux system (Ubuntu >= 20.04) with:
* [Nextflow][nf-install] (`>=22.10.0.5826`)
* [Docker][d-install] (`>=20.10.16`)

Your user must be able to run Docker without elevated privileges (see the
[Docker post-install guide](https://docs.docker.com/engine/install/linux-postinstall/)
if needed).

[Back to top](#)

## Usage
The pipeline handles input from Illumina, IonTorrent or Nanopore in `.fastq` (also gzipped) or `.bam` format. By default, the input is assumed to be `.fastq`, in the case of `.bam` input, [`--bam_input`](#bam_input) must be included on the command line or set to true in the config file. Read input files can be supplied [directly](#direct-file-paths) as input or specified in a [samplesheet](#samplesheet). Path to this/these input files as well as other parameters are specified on the command line or in the [`.config` file](#c). The pipeline can further run in either [sample](#sample-mode) or [batch](#batch-mode) mode.

### Configuration
Jump to:
* [Required parameters](#required-parameters)

Before running the pipeline, some configuration needs to be done. This is most easily done by supplying one or more [`.config` files](#c). In these, run parameters as well as settings for output, cloud storage, resource allocation, etc can be set.

#### Required parameters
Parameters can be supplied either on the command line prepended with `--` or in the [`.config` file](#c). The following parameters **must** be defined (showed as supplied in a `.config` file):
```groovy
params {
   input = ""
   platform = ""
   subsampling = "" // in case you want to run subsampling of the sample. For basic consensus genome 100 is a good value to set, for high-confidence consensus 200, for deep variant analysis don´t use this parameter (skip subsampling)
   mode = ""      // Consensus or assembly
   pathogen = ""  // SARS-CoV-2 or flu
   hostile_db = "" // Sample agnostic; optional host filtering index (S3 OK)
   reference_genome = ""
   reference_annotation = "" // Only in case of SARS-CoV-2
   nextclade_db = "" // If working with SARS-CoV-2 refer to the full path, if working with flu, don´t select the variant
   primers = ""
   pathogen = "" // SARS-CoV-2 or flu
   nextclade_db = "" // Sample agnositc, only for SARS-CoV-2
   segment_info = "" // path to segment information (.txt). Only applicable when working with Influenza.
   irma_settings = "" // path to the irma setting file (.sh). Only applicable when working with Influenza. Pay attention to sellect the correct one based on the sequencing platform
   update_database = true  // Only applicable when working with Influenza.
   merge-lanes = false     // Only applicable when working with Influenza.
   merge_files = false     // Only applicable when working with Influenza.
}
```

See the [Parameters section](#parameters) for detailed descriptions of above parameters as well as optional and default parameters.

### Input
Jump to:
* [Direct file paths](#direct-file-paths)
* [Samplesheet](#samplesheet)
* [File formats](#file-formats)

The input is passed to the pipeline with the [`--input`](#input-1) command and can be either [direct file paths](#direct-file-paths) or a [samplesheet](#samplesheet).

#### Direct file paths
Direct file paths can only be used when running one sample at the time, i.e. in [sample mode](#sample-mode).
```
--input "path_to_files/sample01.fastq.gz"
```

In the case of paired end reads, the path must use `{1,2}` notation to specify the read pairs:
```
--reads "path_to_files/sample01_R{1,2}.fastq.gz"
```

**Note**: Input must also follow additional requirements:
* File names must be unique
* For valid extensions, see [File formats](#file-formats)
* Path must be enclosed in quotes

#### Samplesheet
The pipeline accepts a samplesheet as input:
```
--input manifest.csv
```

The samplesheet is a comma separated file with the basic format:
If running ion or illumina, the format is:
```
id,reads
sample01,path_to/sample01.fastq.gz
sample02,path_to/sample02.fastq.gz
```

If running nanopore, the format is:
````
id,split_reads
sample01,path_to_folder_for_sample01
sample02,path_to_folder_for_sample02
````
**Note:** Remember also to setup the split_fastq = true in nextflow.config when running nanopore samples

Depending on the platform, the samplesheet will have slightly different headers
and columns:

| Platform                              | Column headers                 |
| :--------------                       | :----------------------------  |
| illumina                              | id,forward,reverse             |
| ion                                   | id,reads                       |
| ion (with `--workflow_type amplicon`) | id,consensus,coverage          |
| nanopore                              | id,long_reads                  |
| nanopore (with `--split-reads`)       | id,split_reads                 |

**Note**: Input must also follow additional requirements:
* File names must be unique
* Valid file extension: `.csv`
* Samplesheet can also specifiy `.bam` files in which case the command line parameter [`--bam_input`](#bam_input) must be used.
* `.bam` and `.fastq` formats cannot be mixed in the same samplesheet.
* For nanopore split, a path to the folder with all the `.fastq` splits must be specified, not the file name itself.

#### File formats
The pipeline accepts files in `.fastq`, `.fastq.gz`, and `.bam`. Since running `.bam` files requires [`--bam_input`](#bam_input) to be specified, it is not possible to mix this file type with the `.fastq` ones in the same run.

### Running the pipeline
Jump to:
* [Sample mode](#sample-mode)
* [Batch mode](#batch-mode)
* [Split batch mode (Nanopore)](#split-batch-mode-nanopore)

Assuming that sample agnostic parameters have been configured in a `.config`
file (see the [Configuration](#configuration) section), the typical command for running the pipeline is as follows:
```bash
nextflow run main.nf \
   -profile prod \
   -c path_to/config_file.config \
   --platform "" \         # specify if "ion", "illumina" or "nanopore"
   --pathogen "" \         # specify if "SARS-CoV-2 or "flu"
   --worflow_type " " \    # specify if "assembly" or "consensus"
   --input "path_to/reads.fastq" \
   --primers "path_to/primers.bed" \
   --reference_genome "path_to/reference.fasta" \
   --reference_annotation "path_to/annotated_reference.bed"    # only in case of SARS-CoV-2
   --irma_settings "path_to/irma_settings.sh"         # Only in case of Inlfuenza
```

This will launch the pipeline with the `prod` configuration profile which is specific to run one sample at the time. There are three profiles bundled with the pipeline, `test` and `prod` and `prod_manual` (used for batch run) (see [`-profile`](#profile) for information about profiles). They run with Docker containers pulled from [quay.io][].

#### Batch mode
The pipeline can be run in batch mode, in which case the following applies:
* Input to `--reads` must be a [samplesheet](#samplesheet)
* Parameters [`--sample_id`](#sample_id) and [`--sample_name`](#sample_name) should not be specified
* All samples supplied must be generated by the same platform (illumina, ion or nanopore)
* All files must have the same extension; either `.fastq` (`.fastq.gz`) or `.bam`

#### Split batch mode (Nanopore)
The pipeline can run with Nanopore split `.fastq` files, in which case the gollowing applies:
* [`--input`](#input-1) must be a [samplesheet](#samplesheet)
* [`--split_fastq`](#split_fastq) must be included on command line or set to `true` in the `.config` file
* Sample sheet must contain headers `id,split_reads` and contain paths to folders:
  ```csv
  id,split_reads
  sample01,path_to/sample01_folder
  sample02,path_to/sample02_folder
  ```
* Parameters [`--sample_id`](#sample_id) and [`--sample_name`](#sample_name) should not be specified
* All samples supplied must be generated by the same platform (nanopore)
* All files must have the same extension; `.fastq` (`.fastq.gz`)

#### Negative control samples (`nk_sample`)
When `--nk_sample` is `true`, **every row** in the input manifest is routed through the negative-control (NK) workflow (for WGS). That flag applies to the **whole Nextflow run**, not to individual rows. See also the `--nk_sample` entry under [Run settings](#run-settings).

**Run NK samples alone.** Do not combine clinical samples and NK samples in a single invocation when using `--nk_sample true`. Typical usage:

1. One run for **only** negative-control samples, with `--nk_sample true` (for example when the manifest uses a fixed `id` such as `NGS`).
2. A separate run for **all other** samples **without** `--nk_sample true` (you can still use a multi-sample manifest in that run).

If you omit `--nk_sample` (default `false`), the pipeline keeps the **legacy** behaviour: rows are split per sample `id` using the internal NK naming pattern, so a **single batch** can still mix NK-shaped and normal sample ids. That only works when the manifest `id` values follow that pattern.

#### Profiles
There are three profiles in `nextflow.config`:
* **test** — intended for continuous integration and automated testing
* **prod** — production profile for single-sample runs (manifest with one sample)
* **prod_manual** — for manually running the pipeline with many samples in a single manifest file

### Output
Jump to:
* [sampleID_results.json](#sampleid_resultsjson)
* [Customize output](#customize-output)

Output is by default written to a `results` folder in the current working directory but can be specified with the [`--output`](#output-1) parameter. If running with the `prod` profile, the output will look as follows:

```bash
# For SARS-CoV-2
./results
  │ sampleID_results.json       # Results summarized in .json format
  │ sampleID_virus_report.html  # Results summarized in a .html report format
  │ sampleID_consensus.fasta    # Consensus file
  │
  └─nextclade                   # Only for --pathogen "SARS-CoV-2"
  │ │ *_nextclade.tsv           # Clade assignment results
  │ │ ...                       # Full nextclade output
  └─pangolin                    # Only for --pathogen "SARS-CoV-2"
  │ │ *_pangolin.csv            # Pangolin results

# For Influenza
  ./results
  │ sampleID_results.json                 # Results summarized in .json format
  │ sampleID_virus_report.html            # Results summarized in a .html report format
  │ sampleID_consensus.fasta              # Consensus file
  │ sampleID_amended_consensus.fasta      # Amended Consensus file
  │
  └─nextclade                             # Only for --pathogen "SARS-CoV-2"
  │ │ *_ha_h5_nextclade                   # Clade assignment results
  │ │ │ *_nextclade.tsv
  │ │ │ *_nextclade.json
  │ │ │ *_nextclade.auspice.json
  │ │ ...                                 # Full nextclade output
  └─irma                                  # Only for --pathogen "flu"
  │ │ fasta                               # Fasta consensus sequence
  │ │ │ *.conseunsus.fasta
  │ │ │ *.variants.csv
  │ │ <sample>_renamed                    # All intermediary files renamed
  │ │ │ *.bam.bai
  │ │ │ *.bam
  │ │ │ *.vcf
  │ │ │ *.fasta
  │ │ │ tables                            # .txt tables with results from the pipeline
  │ │ │ │ *.allAlleles.txt
  │ │ │ │ *.coverage.txt
  │ │ │ │ *.deletions.txt
  │ │ │ │ *.insertions.txt
  │ │ │ │ *.variants.txt
  │ │ │ │ ...                            # Full list of these output for different portions of the virus (A_MP, A_NS, A_PA, A_PB1, A_PB2; A_HA_H5, A_NA_N4, A_NA_N5)
  └─coverage                             # Only for --pathogen "flu"
  │ │ *.txt                              # Coverage results
```
_Links to descriptions of full outputs: [Nextclade][nextclade-out]_.

#### sampleID_results.json
The `sampleID_result.json` file follows format:
<big><pre>
{
   `"Sample_Name": "",` //some comment
   "Sample_ID": "", # some comment [some link](#6--quality-scores)
}
</pre></big>
```json
{
  "sample_name": "sample_name",         STR
  "run_name": "run_name",               STR
  "target": "",                         STR         # SARS_CoV_2 or Flu
  "platform": "",                       STR         # ion, illumina or nanopore
  "pipeline": "PHAS-Viruses",
  "pipeline_version": "1.0.0",
  "primary_result": "",                 STR         # Nextclade clade assignment if SARS-CoV-2 or Irma clade assignment if Influenza
  "secondary_result": "",               STR         # Pangolin lineage if SARS-Cov-2 or Irma list of variants if Influenza
  "qc": {
    "sqs": 98.9             ,           INT         # Output from sqs process, the percentage of reads with a quality score >= 20 (Q20)
    "lqs": 98.6                         INT         # Output from lqs process, the percentage of bases with at least 10x coverage
  },
  "results": {
    "fastqc": {                                     # FASTQC output
      "version": [ ]                                # FASTQC version
    },
    "hostile": {                                    # Hostile host-filtering output
      "version": ""                     STR         # Hostile version
      "data": {}                        OBJ         # Summary metrics (reads removed, etc.)
    },
    "bcftools_ambigous_consensus": {                # BCFtools consensus output
      "data": " ",                      STR         # Number of variants to which it is applied
      "version": " "                    STR         # BCFtools consensus version
    },
    "irma_vcf": {                       LIST        # Irma_vcf output, only applicable when working with pathogen = "flu"
      "data": {
        "vcf": [{ }]                    LIST        # List of each chromossome variation
      },
      "version": " "                    STR          # Version of Irma_vcf tool
    },
    "irma": {                           LIST        # Irma output, only applicable when working with pathogen = "flu"
      "data": {
        "allAlleles": {},               LIST        # List of allAlleles variation
        "coverage": {},                 LIST        # List of number of deletions, consensus, ambiguous, consensus_count
        "deletions": {},                LIST        # List of deletions when applicable
        "insertions": {},               LIST        # List of insertions when applicable
        "variant": {},                  LIST        # List of variants when applicable
        "read_counts": {},              LIST        # List of read counts when applicable
        "amended_consensus": {},        LIST        # List of ammended consensus when applicable
      },
      "version": " "                    STR          # Version of Irma_vcf tool
    },
    "samtools": {                                   # Samtools output
      "version": " "                    STR         # Samtools version
    },
    "ivar": {                                       # iVar output
      "version": " "                    STR         # ivar version
    },
     "nextclade": {                     LIST        # Nextclade output
      "data": {
        "schemaVersion":"",             STR         # Schema version of nextclade
        "nextcladeAlgoVersion":"",      STR         # Nextclade Algorithm version
        "createdAt": "",                DATE        # Date and time when this was created
            {
            "Short_clade": { }          LIST        # Info about the clade
            "Subclade": { }             LIST        # Info about the subclade
            "ProposedSubClade": { }     LIST        # Info about proposed subclade
            }
        "phenotypeAttrKeys": "",        STR
        "refNodes": { },                LIST
        "index": "",                    INT
        "seqName":""                    STR
        "reName":""                     STR
        "substitutions": {},            LIST        # List of substitutions
        "totalSubstitutions":"",        INT
        "deletions": {},                LIST        # List of deletions
        "totalDeletions": "",           INT
        "insertions": {},               LIST        # List of insertions
        "totalInsertions":"",           INT
        "missing": {},                  LIST        # List of missing
        "totalMissing":"",              INT
        "nonACTGTNs": {},               LIST        # List of nonACTGTNs
        "totalNonACTGTNs":"",           INT
        "nucleotideComposition": {},   LIST        # List of nucleotide composition totals
        "frameShifts": {},              LIST        # List of frameshift occurencies
        "totalFrameShifts":"",          INT
        "aaSubstitutions": {},          LIST        # List of aminoacid substitutions
        "totalAminoacidSubstitutions":"", INT
        "aaDeletions": {},              LIST        # List of aminoacid deletions
        "totalAminoacidDeletions": "",  INT
        "aaInsertions": {},             LIST        # List of aminoacid insertions
        "totalAminoacidInsertions":"",  INT
        "unknownAaRanges": {},          LIST        # List of unknow aminoacid ranges
        "totalUnknownAa": "",           INT
        "aaChangesGroups" {},           LIST        # List of aminoacid changes in groups
        "aaSubs": {},                   LIST        # List of aminoacid substitutions
        "aaDels": {},                   LIST        # List of aminoacid deletions
        "nucDelRanges": {},             LIST        # List of nucleotides deletion ranges
        "nucToAaMuts": {},              LIST        # List of nucleotides to aminoacids mutations
        "privateNucMutations": {},      LIST of Lists # List of nucleotides mutations
        "privateAaMutations": {},      LIST of Lists # List of aminoacid mutations
        "cladeFounderInfo": {},        LIST of Lists # List of clade informations
        "Subclade": {},                LIST of Lists # List of subclade informations
        "warnings": {}                 LIST  # List of warnings when running nextclade
      },
      "version": " "                    STR          # nextclade version
    },
    "extra": {
      "fastqc": {
        "data": {},          LIST of Lists       # QC information
        "version": ""       STR
      },
    },
    "trace": {},            LIST
    "schema_version": ""    STR
}
```

#### Customize output
Customized output can also be specified in the `.config` file using the [process scope][nf-process] and [publishDir directive][nf-pubdir], e.g:
```groovy
process {
   withName: "processname" {
      publishDir = [path: "${params.output}/somepath", mode: "copy"]
   }
}
```

### Parameters
Jump to:
* [Input/Output](#inputoutput)
* [Run settings](#optional-run-settings)
* [Databases and references](#databases-and-references)
* [Miscellaneous](#miscellaneous)

#### Input/Output
##### `--input`
Path to reads or samplesheet, see [Input section](#input).

##### `--primers`
Path to primer file (.bed), see [cov_primers.bed](cov_primers.bed) for example.

##### `--bam_input`
Optional. A boolean indicating if input read files are in `.bam` format. By default `false`.

##### `--split_fastq`
Optional. A boolean indicating if input `.fastq` files are split in multiple chunks. By default `false`.

##### `--output`
Optional. Path to output folder. By default `"./results"`. Will be created if it does not exist.

#### Run settings
##### `--platform`
Quoted string indicating the sequencing platform for the reads. Accepts either of `"illumina"`, `"ion"` or `"nanopore"`.

##### `--mode`
Can be either of `assembly` or `consensus`, see
[step 2 in Pipeline Summary](#create-consensus-sequence-alternatively-assembly) for details on the two options.

##### `--nk_sample`
Optional. Boolean, default `false`. When `true`, all input rows are treated as negative-control samples and sent through the NK workflow (WGS only). Use when the manifest no longer encodes NK in the sample `id` (for example a fixed `id` for every sample). **Do not mix** clinical and NK samples in the same run with `--nk_sample true`; run NK controls in a **separate** invocation. See [Negative control samples (`nk_sample`)](#negative-control-samples-nk_sample).

##### `--pathogen`
A string indicating what pathogen is expected. Currently only supports "SARS-CoV-2" and "flu" (Influenza). 

##### `--pangolin_mode`
A string indicating the inference engine to use for assigning lineage. Accepts either of `"accurate"`, `"fast"`, `"pangolearn"` or `"usher"`, see
[cov-lineages.org][] for details. By default `"accurate"`.

##### `--quality`
Minimum quality threshold for sliding window to pass for primer trimming. By default `5`.

##### `--skip_scorpio`
Skip scorpio during pangolin lineage assignment, see [cov-lineages.org][] for details. By default `true`.

##### `--irma_settings`
Path to the settings.sh file used to define the parameters for running irma. Only valid for Influenza. By default `empty`. See [irma][] for details.

##### `--segment_info`
Path to file with flu segment information. Only valid for Influenza. By default `empty`.

#### Databases and references
##### `--hostile_db`
Optional. Path to a pre-downloaded [Hostile][] index directory used for host filtering (local or S3). If not provided, host filtering is skipped. See [Hostile indexes][hostile-indexes].

##### `--nextclade_db`
Path to Nextclade dataset folder. Instructions can be found [here][nextclade-db].

##### `--reference_genome`
Path to a reference genome (`.fasta`). Used for creating consensus sequence and as input to Nextclade.

##### `--reference_annotation`
Path to reference genome annotation (`.bed`). Used in the report for plotting the genes in the amplicon coverage plot. Only necessary to run SARS-CoV-2.

#### Miscellaneous
##### `--sample_id`
Optional. A quoted string indicating the sample ID. Will be used in the generation of `sampleID_results.json` and `sampleID_bacteria_report.html` files. If not specified the pipeline will use file names as sample IDs. By default
empty. **Use only when running in [sample mode](#sample-mode)**.

##### `--sample_name`
Optional. A quoted string indicating the sample name. Will be used in the generation of `sampleID_results.json` and `sampleID_bacteria_report.html` files. Can be same as `--sample_id`. If not specified the pipeline will use file names
as sample names. By default empty. **Use only when running in [sample mode](#sample-mode)**.

##### `--rmd_template`
Optional. Path to an R Markdown file from which the report will be generated. By default, [assets/bacteria_report.Rmd](assets/bacteria_report.Rmd) is used.

##### `--rmd_stylesheet`
Optional. Path to a CSS stylesheet used by the `--rmd_template`. By default, [assets/styles.css](assets/styles.css) is used.

### Core Nextflow arguments
Jump to:
* [-profile](#profile)
* [-C](#c)
* [-resume](#resume)
* [-with-report](#with-report)
* [-log](#log)

#### `-profile`
Use this parameter to choose a configuration profile. Profiles are defined in
the `.config` files and can give configuration presets for different compute
environments. Profiles bundled with the pipeline include `test`, `prod`, and
`prod_manual` (see [nextflow.config](nextflow.config) for the specific settings).
Additional profiles can be added in alternative `.config` files, e.g. by
adding:
```
profiles {
   my_profile {
      ...
   }
}
```

Note that multiple profiles can be loaded, for example:
`-profile test,my_profile` - the order of arguments is important! They are
loaded in sequence, so later profiles can overwrite earlier profiles.

If -profile is not specified, the pipeline will run locally and expect all
software to be installed and available on the PATH. This is not recommended.

#### `-C`
Use `-C` or `-c` to specify the path to a specific config file. `-C` will
overwrite any default `.config` file, whereas `-c` will merge the specified
files with the default. Multiple files can be given, in which case the order in
which they are given will determine which one will take precedence.

For a full description of how to use this tag and the options for `.config`
files, see [Nextflow's configuration documentation][nf-config].

#### `-resume`
Use `-resume` to execute the script using the cached results. This is useful to
continue executions that was stopped by an error.

#### `-with-report`
Use `-with-report nf_metrics.html` to generate an execution report. This
contains usefule information about workflow execution such as resources and
tasks, see [here][nf-metrics] for more information.

#### `-log`
Use `-log` to specify the output path for the nextflow log file. By default log
is written to `.nextflow.log`.

[Back to top](#phas-viruses)

## Contact
| Name                     | Roll         | Email                                                  |
| :-----                   | :-----       | :-----                                                 |
| Oskar Karlsson Lindsjö   | Project lead | oskar.k.Lindsjo@folkhalsomyndigheten.se                |
| Hadrien Gourlé           | Developer, maintainer    | hadrien.gourle@folkhalsomyndigheten.se                 |
| Marcela Pereira          | Developer    | marcela.pereira@folkhalsomyndigheten.se        |


[Back to top](#phas-viruses)

## License
Copyright (C) 2026 Folkhälsomyndigheten

PHAS-Bacteria is free software: you can redistribute it and/or modify it under
the terms of the GNU Affero General Public License as published by the Free
Software Foundation, either version 3 of the License, or (at your option) any
later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE. See the [LICENSE](LICENSE) file for details.

SPDX-License-Identifier: AGPL-3.0-or-later

[Back to top](#phas-viruses)


[nf-install]: https://www.nextflow.io/docs/latest/getstarted.html
[nf-config]: https://www.nextflow.io/docs/latest/config.html#
[nf-process]: https://www.nextflow.io/docs/latest/config.html#scope-process
[nf-pubdir]: https://www.nextflow.io/docs/latest/process.html#publishdir
[nf-aws]: https://www.nextflow.io/docs/latest/amazons3.html
[nf-metrics]: https://www.nextflow.io/docs/latest/tracing.html#execution-report
[Docker]: https://www.docker.com/
[d-install]: https://docs.docker.com/engine/install/ubuntu/
[dsl2]: https://www.nextflow.io/docs/latest/dsl2.html
[Nathalie Nilsson]: mailto:nathalie.nilsson@konsult.folkhalsomyndigheten.se
[Hadrien Gourlé]: mailto:hadrien.gourle@folkhalsomyndigheten.se
[Alonso Serrano Alvarez]: mailto:alonso.serrano.alvarez@konsult.folkhalsomyndigheten.se
[Marcela Pereira]: mailto:marcela.pereira@folkhalsomyndigheten.se
[quay.io]: https://quay.io/
[Nextclade]: https://clades.nextstrain.org/
[nextclade-out]: https://docs.nextstrain.org/projects/nextclade/en/stable/user/output-files/index.html
[Pangolin]: https://cov-lineages.org/resources/pangolin.html
[Nextflow]: https://www.nextflow.io/
[Docker]: https://www.docker.com/
[fastqc]: https://www.bioinformatics.babraham.ac.uk/projects/fastqc/
[fastp]: https://github.com/OpenGene/fastp
[Fastplong]: https://github.com/OpenGene/fastplong
[Hostile]: https://github.com/bede/hostile
[hostile-indexes]: https://github.com/bede/hostile#indexes

[bwa-mem]: http://bio-bwa.sourceforge.net/
[minimap2]: https://github.com/lh3/minimap2
[ivar-trim]: https://andersen-lab.github.io/ivar/html/manualpage.html
[Medaka]: https://github.com/nanoporetech/medaka
[mpileup]: http://www.htslib.org/doc/samtools-mpileup.html
[depth]: http://www.htslib.org/doc/samtools-depth.html
[SPAdes]: https://github.com/ablab/spades
[Flye]: https://github.com/fenderglass/Flye
[cov-lineages.org]: https://cov-lineages.org/resources/pangolin/usage.html
[nextclade-db]: https://docs.nextstrain.org/projects/nextclade/en/stable/user/input-files/02-reference-sequence.html
[Irma]: https://bmcgenomics.biomedcentral.com/articles/10.1186/s12864-016-3030-6
