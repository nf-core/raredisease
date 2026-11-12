# nf-core/raredisease: Usage

**We recommend reading this documentation on the nf-core website: [https://nf-co.re/raredisease/usage](https://nf-co.re/raredisease/usage)**

Table of contents:

- [nf-core/raredisease: Usage](#nf-coreraredisease-usage)
  - [Introduction](#introduction)
  - [Prerequisites](#prerequisites)
  - [Run nf-core/raredisease with test data](#run-nf-coreraredisease-with-test-data)
    - [Updating the pipeline](#updating-the-pipeline)
  - [Run nf-core/raredisease with your data](#run-nf-coreraredisease-with-your-data)
    - [Samplesheet](#samplesheet)
      - [Samplesheet for BAM file input](#samplesheet-for-bam-file-input)
      - [Samplesheet for CRAM file input](#samplesheet-for-cram-file-input)
      - [Samplesheet for VCF file input](#samplesheet-for-vcf-file-input)
    - [Reference files and parameters](#reference-files-and-parameters)
      - [1. Alignment](#1-alignment)
    - [BAM QC metrics tool](#bam-qc-metrics-tool)
    - [Estimated sex](#estimated-sex)
      - [2. QC stats from the alignment files](#2-qc-stats-from-the-alignment-files)
      - [3. Repeat expansions](#3-repeat-expansions)
      - [4. Variant calling - SNV](#4-variant-calling---snv)
      - [5. Variant calling - Structural variants](#5-variant-calling---structural-variants)
      - [6. Copy number variant calling](#6-copy-number-variant-calling)
      - [7. SNV annotation \& Ranking](#7-snv-annotation--ranking)
      - [8. SV annotation \& Ranking](#8-sv-annotation--ranking)
      - [9. Mitochondrial annotation](#9-mitochondrial-annotation)
      - [10. Mobile element calling](#10-mobile-element-calling)
      - [11. Mobile element annotation](#11-mobile-element-annotation)
      - [12. Prepare data for CNV visualisation in Gens](#12-prepare-data-for-cnv-visualisation-in-gens)
      - [Run the pipeline](#run-the-pipeline)
        - [Direct input in CLI](#direct-input-in-cli)
        - [Import from a config file (recommended)](#import-from-a-config-file-recommended)
  - [Best practices](#best-practices)
  - [Core Nextflow arguments](#core-nextflow-arguments)
    - [`-profile`](#-profile)
    - [`-resume`](#-resume)
    - [`-c`](#-c)
  - [Custom configuration](#custom-configuration)
    - [Resource requests](#resource-requests)
    - [Custom Containers](#custom-containers)
    - [Custom Tool Arguments](#custom-tool-arguments)
      - [nf-core/configs](#nf-coreconfigs)
    - [Run Sentieon](#run-sentieon)
    - [Running in the background](#running-in-the-background)
    - [Nextflow memory requirements](#nextflow-memory-requirements)
    - [Running the pipeline without Internet access](#running-the-pipeline-without-internet-access)

## Introduction

nf-core/raredisease is a bioinformatics best-practice analysis pipeline to call, annotate and score variants from WGS/WES of rare disease patients. The pipeline is built using Nextflow.

## Prerequisites

1. Install Nextflow (>=25.10.4) using the instructions [here.](https://nextflow.io/docs/latest/getstarted.html#installation)
2. Install one of the following technologies for full pipeline reproducibility: Docker, Singularity, Podman, Shifter or Charliecloud.
   > Almost all nf-core pipelines give you the option to use conda as well. However, some tools used in the raredisease pipeline do not have a conda package so we do not support conda at the moment.

## Run nf-core/raredisease with test data

Before running the pipeline with your data, we recommend running it with the test dataset available [here](https://github.com/nf-core/test-datasets/tree/raredisease). You do not need to download the data as the pipeline is configured to fetch that data automatically for you when you use the test profile.

Run the following command, where YOURPROFILE is the package manager you installed on your machine. For example, `-profile test,docker` or `-profile test,singularity`:

```
nextflow run nf-core/raredisease \
    -revision dev -profile test,<YOURPROFILE> \
    --outdir <OUTDIR>
```

> Check [nf-core/configs](https://github.com/nf-core/configs/tree/master/conf) to see if a custom config file to run nf-core pipelines already exists for your institute. If so, you can simply use `-profile test,<institute>` in your command. This enables the appropriate package manager and sets the appropriate execution settings for your machine.
> NB: The order of profiles is important! They are loaded in sequence, so later profiles can overwrite earlier profiles.

Running the command creates the following files in your working directory:

```
work                # Directory containing the Nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other Nextflow hidden files, like history of pipeline logs.
```

Test profile runs the pipeline with a case containing three samples, but if you would like to test the pipeline with one sample, use `-profile test_singleton,<YOURPROFILE>`.

:::note
The default cpu and memory configurations used in raredisease are written keeping the test profile (&dataset, which is tiny) in mind. You should override these values in configs to get it to work on larger datasets. Check the section `custom-configuration` below to know more about how to configure resources for your platform.
:::

### Updating the pipeline

The above command downloads the pipeline from GitHub, caches it, and tests it on the test dataset. When you run the command again, it will fetch the pipeline from cache even if a more recent version of the pipeline is available. To make sure that you're running the latest version of the pipeline, update the cached version of the pipeline by including `-latest` in the command.

## Run nf-core/raredisease with your data

Running the pipeline involves three steps:

1. Prepare a samplesheet
2. Gather all required references
3. Supply samplesheet and references, and run the command

#### Samplesheet

A samplesheet is used to provide information about the sample(s) to the pipeline in CSV format, including the path to the FASTQ files and other metadata such as sex and phenotype.

The nf-core/raredisease pipeline accepts FASTQ files, SPRING files, BAM files, or CRAM files as input. Currently, the pipeline does not support single-end data from Illumina, and mitochondrial SV calling with MitoSAlt and saltshaker does not run with BAM or CRAM file input. The pedigree information in the samplesheet (sex and phenotype) should be provided in the same format as a [PED file](https://gatk.broadinstitute.org/hc/en-us/articles/360035531972-PED-Pedigree-format), with sex indicated as 1 for male, 2 for female, and other for unknown.

| Fields        | Description                                                                                                                                                                                                                    |
| ------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `sample`      | Custom sample name. This entry will be identical for multiple sequencing libraries/runs from the same sample.                                                                                                                  |
| `lane`        | Used to generate separate channels during the alignment step. It is of string type, and we recommend using a combination of flowcell and lane to distinguish between different runs of the same sample.                        |
| `fastq_1`     | Absolute path to FASTQ file for Illumina short reads 1. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                                                                 |
| `fastq_2`     | Absolute path to FASTQ file for Illumina short reads 2. File has to be gzipped and have the extension ".fastq.gz" or ".fq.gz".                                                                                                 |
| `spring_1`    | Full path to spring-compressed file for read 1 or for reads 1 and 2. The Fastq file has to be first gzipped, then spring-compressed, and it must have the extension `.spring`.                                                 |
| `spring_2`    | Full path to spring-compressed file for read 2. The Fastq file has to be first gzipped, then spring-compressed, and it must have the extension `.spring`.                                                                      |
| `bam`         | Full path to a duplicate-marked BAM file containing alignments.                                                                                                                                                                |
| `bai`         | Full path to a BAM index file.                                                                                                                                                                                                 |
| `cram`        | Full path to a duplicate-marked CRAM file containing alignments.                                                                                                                                                               |
| `crai`        | Full path to a CRAM index file.                                                                                                                                                                                                |
| `sex`         | Sex (1=male; 2=female; for unknown sex use 0 or 'other'). For `0`/`other` samples, the estimated sex can be used in sex-dependent steps, see [Estimated sex](#estimated-sex).                                                  |
| `phenotype`   | Affected status of patient (0 = missing; 1=unaffected; 2=affected).                                                                                                                                                            |
| `paternal_id` | Sample ID of the father, can be blank if the father isn't part of the analysis or for samples other than the proband.                                                                                                          |
| `maternal_id` | Sample ID of the mother, can be blank if the mother isn't part of the analysis or for samples other than the proband.                                                                                                          |
| `case_id`     | Case ID, for the analysis used when generating a family VCF. All rows in a samplesheet must belong to the same case and share one `case_id`; to analyse several cases or unrelated singletons, run the pipeline once per case. |
| `customer_id` | Optional external/customer identifier for the sample. If provided, it is used instead of `sample` to label Saltshaker HTML reports and to rename the sample in the VCF2CYTOSURE output; defaults to `sample` if left blank.    |

It is also possible to include multiple runs of the same sample in a samplesheet. For example, when you have re-sequenced the same sample more than once to increase sequencing depth. In that case, the `sample` identifiers in the samplesheet have to be the same. The pipeline will align the raw read/read-pairs independently before merging the alignments belonging to the same sample. Below is an example for a trio with the proband sequenced across two lanes:

| sample   | lane | fastq_1                          | fastq_2                          | sex | phenotype | paternal_id | maternal_id | case_id |
| -------- | ---- | -------------------------------- | -------------------------------- | --- | --------- | ----------- | ----------- | ------- |
| AEG588A1 | 2    | AEG588A1_S1_L002_R1_001.fastq.gz | AEG588A1_S1_L002_R2_001.fastq.gz | 1   | 2         | AEG588A3    | AEG588A2    | fam_1   |
| AEG588A1 | 3    | AEG588A1_S1_L003_R1_001.fastq.gz | AEG588A1_S1_L003_R2_001.fastq.gz | 1   | 2         | AEG588A3    | AEG588A2    | fam_1   |
| AEG588A2 | 4    | AEG588A2_S1_L004_R1_001.fastq.gz | AEG588A2_S1_L004_R2_001.fastq.gz | 2   | 1         |             |             | fam_1   |
| AEG588A3 | 4    | AEG588A3_S1_L004_R1_001.fastq.gz | AEG588A3_S1_L004_R2_001.fastq.gz | 1   | 1         |             |             | fam_1   |

If you would like to see more examples of what a typical samplesheet looks like for a singleton and a trio, follow these links, [singleton](https://github.com/nf-core/test-datasets/blob/raredisease/testdata/samplesheet_single.csv) and [trio](https://github.com/nf-core/test-datasets/blob/raredisease/testdata/samplesheet_trio.csv).

##### Samplesheet for BAM file input

The nf-core/raredisease pipeline can handle duplicate-marked BAM files as input. In such cases, samplesheet should contain the following columns:

| Fields        | Description                                                                                                                                                                                                                    |
| ------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `sample`      | Custom sample name. This entry will be identical for multiple sequencing libraries/runs from the same sample.                                                                                                                  |
| `bam`         | Absolute path to a duplicate-marked BAM file.                                                                                                                                                                                  |
| `bai`         | Absolute path to the BAM index file (.bai).                                                                                                                                                                                    |
| `sex`         | Sex (1=male; 2=female; for unknown sex use 0 or 'other'). For `0`/`other` samples, the estimated sex can be used in sex-dependent steps, see [Estimated sex](#estimated-sex).                                                  |
| `phenotype`   | Affected status of patient (0 = missing; 1=unaffected; 2=affected).                                                                                                                                                            |
| `paternal_id` | Sample ID of the father, can be blank if the father isn't part of the analysis or for samples other than the proband.                                                                                                          |
| `maternal_id` | Sample ID of the mother, can be blank if the mother isn't part of the analysis or for samples other than the proband.                                                                                                          |
| `case_id`     | Case ID, for the analysis used when generating a family VCF. All rows in a samplesheet must belong to the same case and share one `case_id`; to analyse several cases or unrelated singletons, run the pipeline once per case. |
| `customer_id` | Optional external/customer identifier for the sample. If provided, it is used instead of `sample` to label Saltshaker HTML reports and to rename the sample in the VCF2CYTOSURE output; defaults to `sample` if left blank.    |

If you would like to see an example of what a typical samplesheet looks like in this case, follow this [link.](https://github.com/nf-core/test-datasets/blob/raredisease/testdata/samplesheet_bam.csv)

##### Samplesheet for CRAM file input

The nf-core/raredisease pipeline can handle duplicate-marked CRAM files as input. CRAM is a more space-efficient alternative to BAM and requires the reference genome FASTA (`--fasta`) to decode. In such cases, samplesheet should contain the following columns:

| Fields        | Description                                                                                                                                                                                                                    |
| ------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `sample`      | Custom sample name. This entry will be identical for multiple sequencing libraries/runs from the same sample.                                                                                                                  |
| `cram`        | Absolute path to a duplicate-marked CRAM file.                                                                                                                                                                                 |
| `crai`        | Absolute path to the CRAM index file (.crai).                                                                                                                                                                                  |
| `sex`         | Sex (1=male; 2=female; for unknown sex use 0 or 'other'). For `0`/`other` samples, the estimated sex can be used in sex-dependent steps, see [Estimated sex](#estimated-sex).                                                  |
| `phenotype`   | Affected status of patient (0 = missing; 1=unaffected; 2=affected).                                                                                                                                                            |
| `paternal_id` | Sample ID of the father, can be blank if the father isn't part of the analysis or for samples other than the proband.                                                                                                          |
| `maternal_id` | Sample ID of the mother, can be blank if the mother isn't part of the analysis or for samples other than the proband.                                                                                                          |
| `case_id`     | Case ID, for the analysis used when generating a family VCF. All rows in a samplesheet must belong to the same case and share one `case_id`; to analyse several cases or unrelated singletons, run the pipeline once per case. |
| `customer_id` | Optional external/customer identifier for the sample. If provided, it is used instead of `sample` to label Saltshaker HTML reports and to rename the sample in the VCF2CYTOSURE output; defaults to `sample` if left blank.    |

> [!NOTE]
> CRAM decoding requires the reference genome FASTA. Make sure `--fasta` (or `--genome`) is set when running with CRAM input. Mitochondrial SV calling with MitoSAlt and saltshaker does not support CRAM input.

##### Samplesheet for VCF file input

The nf-core/raredisease pipeline can also accept precalled, case-level VCF files, skipping the corresponding calling step(s) and feeding the supplied VCF directly into annotation. This is useful for reannotating or re-ranking variants without rerunning calling from FASTQ/BAM/CRAM. Precalled VCFs are supplied via three generic columns, one row per variant type:

| Fields   | Description                                                                                                   |
| -------- | ------------------------------------------------------------------------------------------------------------- |
| `sample` | Custom sample name. This entry will be identical for multiple sequencing libraries/runs from the same sample. |
| `vcf`    | Absolute path to a bgzipped, precalled VCF file (`.vcf.gz`).                                                  |
| `tbi`    | Absolute path to the tabix index of the VCF file (`.vcf.gz.tbi`).                                             |
| `type`   | The variant type contained in the VCF. One of `snv`, `sv`, `mt`, `me`, or `repeat`.                           |

Each precalled VCF must contain only the variant type it declares in `type`: a nuclear (non-mitochondrial) VCF for `snv`, an MT-only VCF for `mt`, an SVDB-merged structural variant VCF for `sv`, an SVDB-merged mobile-element VCF (matching `CALL_MOBILE_ELEMENTS` output) for `me`, and an SVDB-merged repeat-expansion VCF (matching `CALL_REPEAT_EXPANSIONS` output, before Stranger annotation) for `repeat`. Since a precalled VCF represents the whole case (it's already jointly called across the family, not a single sample), parents and other unaffected relatives are referenced purely through the existing `paternal_id`/`maternal_id` columns on the proband's row(s) and never get their own samplesheet row — they're assumed to already be genotyped inside the supplied VCF.

Below is an example samplesheet for a trio where all five variant types have been precalled for the case. Note that `father` and `mother` are referenced by ID only and never appear as their own rows:

| sample  | vcf                   | tbi                       | type   | sex | phenotype | paternal_id | maternal_id | case_id |
| ------- | --------------------- | ------------------------- | ------ | --- | --------- | ----------- | ----------- | ------- |
| proband | proband_snv.vcf.gz    | proband_snv.vcf.gz.tbi    | snv    | 1   | 2         | father      | mother      | fam_1   |
| proband | proband_sv.vcf.gz     | proband_sv.vcf.gz.tbi     | sv     | 1   | 2         | father      | mother      | fam_1   |
| proband | proband_mt.vcf.gz     | proband_mt.vcf.gz.tbi     | mt     | 1   | 2         | father      | mother      | fam_1   |
| proband | proband_me.vcf.gz     | proband_me.vcf.gz.tbi     | me     | 1   | 2         | father      | mother      | fam_1   |
| proband | proband_repeat.vcf.gz | proband_repeat.vcf.gz.tbi | repeat | 1   | 2         | father      | mother      | fam_1   |

**What's possible:**

- Supplying precalled VCFs for all variant types applicable to the case (`snv` + `sv` + `mt` + `me` + `repeat` for WGS, `snv` + `sv` + `mt` for mito, or just `snv` + `sv` for WES without `--run_mt_for_wes`) to run annotation/ranking only, with no calling at all.
- Supplying precalled VCFs for only a subset of types, as long as calling for the remaining type(s) is explicitly disabled with `--skip_subworkflows`. For example, a WGS case with only `snv`/`sv` VCFs needs `--skip_subworkflows mt_snv_calling,me_calling,repeat_calling` added on the command line, since MT, mobile-element, and repeat-expansion calling would otherwise run by default for WGS but there's no alignment data to call them from.
- Mixing precalled and freshly-called cases across **different** runs/samplesheets — the restrictions below apply per case, not pipeline-wide.

**What's not possible** (the pipeline validates these and errors out with a specific message rather than silently producing empty output):

- Mixing `vcf` rows with `fastq`/`spring`/`bam`/`cram` rows for the **same case**. A row in the samplesheet may only specify one data type (`fastq`, `spring`, `bam`, `cram`, or `vcf`) — mixing, for example, `fastq_1` and `vcf` in the same row is rejected by the schema — and a case as a whole must be either fully precalled or fully processed from raw/aligned reads, never both.
- Leaving a variant type uncovered. If a case has any precalled VCF, every other type that's still relevant to the analysis must either also have a precalled VCF or have its calling explicitly skipped via `--skip_subworkflows` — the pipeline checks this upfront and errors out immediately, before any channels are built, naming exactly which type(s) are missing.
- Supplying two different VCFs for the same `type` within the same case (conflicting precalled VCFs for one case).
- A `type` value other than `snv`, `sv`, `mt`, `me`, or `repeat` (schema-enforced). Note there is no separate `mt_sv` type: nuclear and mitochondrial SV calls (MitoSalt/SaltShaker) are merged into one VCF before annotation/ranking, so a `sv` VCF is expected to already include mitochondrial SV calls if you want them represented — merge them in yourself before supplying it.

#### Reference files and parameters

In nf-core/raredisease, references can be supplied using parameters listed [here](https://nf-co.re/raredisease/dev/parameters).

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/raredisease -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: "./samplesheet.csv"
outdir: "./results/"
genome: "GRCh37"
```

Note that the pipeline is modular in architecture. It offers you the flexibility to choose between different tools. For example, you can align with bwamem2 or bwa or Sentieon BWA mem and call SNVs with either DeepVariant or Sentieon DNAscope. You also have the option to turn off sections of the pipeline if you do not want to run the. For example, snv annotation can be turned off by adding `--skip_subworkflows snv_annotation` flag in the command line, or by setting it to true in a parameter file. This flexibility means that in any given analysis run, a combination of tools included in the pipeline will not be executed. So the pipeline is written in a way that can account for these differences while working with reference parameters. If a tool is not going to be executed during the course of a run, parameters used only by that tool need not be provided. For example, for SNV calling if you use DeepVariant as your variant caller, you need not provide the parameter `--ml_model`, which is only used by Sentieon DNAscope.

The pipeline is modular — individual tools and subworkflows can be skipped using `--skip_tools` and `--skip_subworkflows` (comma-separated). The valid values are:

| `--skip_tools`                                                                                                                                                                                     |
| -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `cnvnator`, `fastp`, `fastqc`, `gatkcontamination`, `gens`, `germlinecnvcaller`, `manta`, `mitosalt`, `ngsbits`, `peddy`, `smncopynumbercaller`, `tiddit`, `vcf2cytosure`, `vep_sv`, `verifybamid` |

| `--skip_subworkflows`                                                                                                                                                                                                                                   |
| ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `generate_clinical_set`, `me_annotation`, `me_calling`, `mt_annotation`, `mt_snv_calling`, `mt_subsample`, `mt_sv_calling`, `repeat_annotation`, `repeat_calling`, `snv_annotation`, `snv_calling`, `somalier_sex_check`, `sv_annotation`, `sv_calling` |

nf-core/raredisease consists of several tools used for various purposes. For convenience, we have grouped those tools under the following categories:

1. Alignment (bwamem2/bwa/bwameme/Sentieon BWA mem)
2. QC stats from the alignment files
3. Repeat expansions (ExpansionsHunter & Stranger)
4. Variant calling - SNV (DeepVariant/Sentieon DNAscope)
5. Variant calling - Structural variants (SV) (Tiddit & Manta)
6. Copy number variant calling (GATK's GermlineCNVCaller)
7. SNV annotation & ranking (rohcall, vcfanno, ensembl VEP, GENMOD)
8. SV annotation & ranking (SVDB query, ensembl VEP, GENMOD)
9. Mitochondrial annotation

> We have only listed the groups that require at least one input from the user. For example, the pipeline also runs SMNCopyNumberCaller, but it does not require any input other than the bam files passed by the pipeline. Hence, it is not mentioned in the list above. To know more about the tools used in the pipeline check the [README](https://nf-co.re/raredisease).

The mandatory and optional parameters for each category are tabulated below.

> Alignment, QC stats, repeat expansions, SNV & SV variant calling are run by default. Hence, the mandatory parameters used by those features will always have to be provided to the pipeline.

##### 1. Alignment

| Mandatory                      | Optional                        |
| ------------------------------ | ------------------------------- |
| aligner<sup>1</sup>            | fasta_fai<sup>4</sup>           |
| fasta<sup>2</sup>              | bwamem2<sup>4</sup>             |
| platform                       | bwa<sup>4</sup>                 |
| mito_name/mt_fasta<sup>3</sup> | bwafastalign<sup>4</sup>        |
|                                | bwameme<sup>4</sup>             |
|                                | known_dbsnp<sup>5</sup>         |
|                                | known_dbsnp_tbi<sup>5</sup>     |
|                                | min_trimmed_length<sup>6</sup>  |
|                                | extract_alignments              |
|                                | restrict_to_contigs<sup>7</sup> |
|                                | exclude_alt<sup>8</sup>         |
|                                | duplicates_marker<sup>9</sup>   |

<sup>1</sup>Default value is bwamem2. Other alternatives are bwa, bwafastalign, bwameme and sentieon (requires valid Sentieon license ).<br />
<sup>2</sup>Analysis set reference genome in fasta format, first 25 contigs need to be chromosome 1-22, X, Y and the mitochondria.<br />
<sup>3</sup>If mito_name is provided, mt_fasta can be generated by the pipeline.<br />
<sup>4</sup>fasta_fai, bwa, bwafastalign, bwamem2 and bwameme, if not provided by the user, will be generated by the pipeline when necessary.<br />
<sup>5</sup>Used only by Sentieon.<br />
<sup>6</sup>Default value is 40. Used only by fastp.<br />
<sup>7</sup>Used to limit your analysis to specific contigs. Can be used to remove alignments to unplaced contigs to minimize potential errors. This parameter should be used in conjunction with the `extract_alignments` parameter.<br />
<sup>8</sup>When set to true, alignments to alt/unplaced contigs are removed after alignment using samtools view, retaining only primary chromosomes (GRCh37: 1-22,X,Y,MT / GRCh38: chr1-chr22,chrX,chrY,chrM). Note that this will affect all downstream variant calling, as variants will only be called on these primary chromosomes.<br />
<sup>9</sup>Default value is "markduplicates". Other alternative is "fastdup".<br />

### BAM QC metrics tool

By default, BAM-level QC metrics are collected with Picard (`CollectMultipleMetrics`, `CollectHsMetrics`, `CollectWgsMetrics`).

Set `--qc_metrics_tool riker` to instead collect these metrics with a single [Riker](https://github.com/fulcrumgenomics/riker) `multi` run.

When `riker` is selected it is used regardless of aligner for the alignment, insert-size and GC-bias metrics (and, when a target BED is set, the hybrid-capture metrics), but when `--aligner sentieon` is used the WGS coverage metrics are still produced by Sentieon (matching the Picard path).

Targeted (hybrid-capture) metrics are produced only when a target BED is supplied.

### Estimated sex

The pipeline estimates each sample's sex from the alignment with [ngs-bits `SampleGender`](https://github.com/imgag/ngs-bits) (method set by `--ngsbits_samplegender_method`, default `xy`), unless `ngsbits` is listed in `--skip_tools`. By default this estimate is only reported for QC (via MultiQC and the peddy/somalier sex checks) and is **not** used in the analysis.

`--sex_source` controls whether the estimate feeds the sex-dependent analysis steps (ExpansionHunter, DeepVariant, vcf2cytosure and Gens):

| `--sex_source`          | Behaviour                                                                                                            |
| ----------------------- | -------------------------------------------------------------------------------------------------------------------- |
| `samplesheet` (default) | Always use the samplesheet `sex`.                                                                                    |
| `auto`                  | Use the estimate only for samples whose samplesheet `sex` is `0` or `other`; keep the samplesheet value for `1`/`2`. |
| `estimated`             | Always use the estimate; the samplesheet `sex` is ignored for analysis (a warning is logged when it disagrees).      |

`auto` and `estimated` require the ngs-bits step, so the pipeline exits at start-up if `ngsbits` is in `--skip_tools`. If the estimate is unavailable for a sample (e.g. it comes back `unknown`), that sample falls back to its samplesheet `sex`. The samplesheet `sex` itself is never changed — it is still what peddy/somalier compare the data against, and it's what the PED file feeding peddy/somalier contains. GENMOD instead reads a second, sex-resolved PED, so its X-linked inheritance models can benefit from `--sex_source` too (see [Pedigree](output.md#pedigree)).

If a sample plays a parental role in the pedigree (listed as another sample's `paternal_id`/`maternal_id`), an estimate that would make the resolved pedigree biologically inconsistent — e.g. an ngs-bits estimate of `female` for a father — is rejected in favour of the declared sex, with a warning logged; this does **not** fail the run. This matters most in `estimated` mode, since it would otherwise override even a correctly-declared parent; in `auto` mode it only comes into play when that parent's samplesheet sex is itself `0`/`other`.

##### 2. QC stats from the alignment files

| Mandatory                                                    | Optional                            |
| ------------------------------------------------------------ | ----------------------------------- |
| intervals_wgs<sup>1</sup>                                    |                                     |
| intervals_y<sup>1</sup>                                      |                                     |
| target_bed / (bait_intervals & target_intervals)<sup>2</sup> |                                     |
|                                                              | verifybamid_svd_bed<sup>3</sup>     |
|                                                              | verifybamid_svd_mu<sup>3</sup>      |
|                                                              | verifybamid_svd_ud<sup>3</sup>      |
|                                                              | contamination_sites<sup>4</sup>     |
|                                                              | contamination_sites_tbi<sup>4</sup> |

<sup>1</sup>These files are Picard's style interval list files, comprising the entire genome or only the chromosome Y. A version of these files for GRCh37 and for GRCh38 is supplied in the pipeline assets. These files are not necessary if you are using Sentieon.<br />
<sup>2</sup> If a target_bed file is provided, bait_intervals and target_intervals can be generated by the pipeline.<br />
<sup>3</sup> Used by VerifyBamID2 to check for contamination. These files can either be downloaded from [VerifyBamID2 repository](https://github.com/Griffan/VerifyBamID/tree/master/resource) or created using VerifyBamID2 with custom files as described [here](https://github.com/Griffan/VerifyBamID?tab=readme-ov-file#generating-your-own-resource-files).<br />
<sup>4</sup> Used by GATK CalculateContamination to estimate cross-sample contamination. Provide a VCF of common variants (e.g. `small_exac_common_3.hg38.vcf.gz`) and its tabix index. When not provided, GATK contamination is skipped automatically. Can also be skipped explicitly via `--skip_tools gatkcontamination`.

##### 3. Repeat expansions

| Mandatory                   | Optional                            |
| --------------------------- | ----------------------------------- |
| variant_catalog<sup>1</sup> | filter_expansionhunter<sup>2</sup>  |
|                             | normalize_multiallelics<sup>3</sup> |

<sup>1</sup> We recommend using the catalogs found [here](https://github.com/Clinical-Genomics/reference-files/tree/master/rare-disease/disease_loci/ExpansionHunter-v5.0.0). These catalogs have been extended from the illumina ones to include information on pathogenicity, which is necessary for the workflow.<br />
<sup>2</sup> A bcftools `-e` expression used to exclude repeat expansion calls, applied to each sample's ExpansionHunter VCF before the per-case merge. For example, `'INFO/REPID="HTT" || INFO/REPID~"^HTT_"'` removes HTT (Huntington's disease) records. Default is `null` (no filter).<br />
<sup>3</sup> See section 4 (Variant calling - SNV) for details; this also controls `bcftools norm --multiallelics -both` for ExpansionHunter's own normalization step. Default is `true` (current behavior unchanged).<br />

##### 4. Variant calling - SNV

| Mandatory                  | Optional                            |
| -------------------------- | ----------------------------------- |
| variant_caller<sup>1</sup> | known_dbsnp<sup>2</sup>             |
| ml_model<sup>2</sup>       | known_dbsnp_tbi<sup>2</sup>         |
| analysis_type<sup>3</sup>  | snv_call_region<sup>5</sup>         |
|                            | par_bed<sup>4</sup>                 |
|                            | ml_prob_threshold<sup>2,6</sup>     |
|                            | skip_ml_rescue<sup>2,6</sup>        |
|                            | normalize_multiallelics<sup>7</sup> |

<sup>1</sup>Default variant caller is DeepVariant, but you have the option to use Sentieon as well.<br />
<sup>2</sup>These parameters are only used by Sentieon. The `ml_model` parameter expects a path to a model file (e.g. `dnascope.model`). If Sentieon provides the model in `.bundle` format, unpack it first with `ar models.bundle` and point `--ml_model` to the extracted `dnascope.model` file. `ar` is part of the GNU binutils package.<br />
<sup>3</sup>Default is `wgs`, but you have the option to choose `wes` and `mito` as well.<br />
<sup>4</sup>This parameter is only used by Deepvariant.<br />
<sup>5</sup>Restricts SNV calling to this region for both DeepVariant and Sentieon. Falls back to the padded `--target_bed` (as processed by the pipeline, not the raw file) when not set and `analysis_type` is `wes`; for `wgs`, `target_bed` is not used as a calling restriction (it may be set purely for QC/contamination purposes), so the whole genome is called unless `--snv_call_region` is set explicitly.<br />
<sup>6</sup>Before joint genotyping, 0/0 calls on biallelic gVCF records with `FORMAT/ML[0]` (the probability of 0/0) less than or equal to `ml_prob_threshold` are set to 0/1 or 1/1, whichever is more likely. `ml_prob_threshold` defaults to `0.70`. Set `--skip_ml_rescue` to pass the DNAModelApply gVCFs to GVCFtyper unchanged.<br />
<sup>7</sup>Controls whether `bcftools norm --multiallelics -both` decomposes multiallelic sites into biallelic records, for both DeepVariant and Sentieon SNV calling (also applies to ExpansionHunter repeat expansion calling, see section 3). `bcftools norm` always runs — indels are always left-aligned — this only toggles the `-both` decomposition. Default is `true` (current behavior unchanged). Set to `false` to keep multiallelic sites undecomposed, which can improve indel precision for single-interval runs; see [issue #813](https://github.com/nf-core/raredisease/issues/813) for background.<br />

##### 5. Variant calling - Structural variants

| Mandatory | Optional                       |
| --------- | ------------------------------ |
|           | target_bed                     |
|           | bwa                            |
|           | sv_call_region<sup>1</sup>     |
|           | sv_call_region_tbi<sup>1</sup> |
|           | sv_size_threshold<sup>2</sup>  |

<sup>1</sup> A bgzipped BED file (`.bed.gz`) and its tabix index (`.bed.gz.tbi`) restricting SV calling to specific regions. Both parameters must be supplied together. Currently only consumed by Manta, and only for WGS; for WES, Manta always uses `target_bed` and these parameters have no effect. TIDDIT and CNVnator do not support region restriction and ignore this parameter. Useful for reducing runtime on references with many short contigs such as GRCh38 by limiting analysis to primary chromosomes.
<sup>2</sup> Filters out SVs larger than this value in bp from the merged SV VCF (all callers), after calling and before annotation, e.g. `--sv_size_threshold 1000000` removes SVs larger than 1 Mb. Default is `null` (no filter).
<sup>3</sup> Path to a custom Manta configuration file, passed to `configManta.py` via `--config`. Optional; when not supplied, Manta runs with its built-in defaults.

Manta, TIDDIT, and CNVnator can each be disabled independently via `--skip_tools` (`manta`, `tiddit`, `cnvnator`). TIDDIT and CNVnator run only for WGS, so skipping either is a no-op for WES, where neither tool runs regardless; Manta runs for both WGS and WES and can be skipped in either.

##### 6. Copy number variant calling

| Mandatory                         | Optional |
| --------------------------------- | -------- |
| ploidy_model<sup>1,4</sup>        |          |
| gcnvcaller_model<sup>1,2,4</sup>  |          |
| readcount_intervals<sup>3,4</sup> |          |

<sup>1</sup> Output from steps 3 & 4 of GATK's CNV calling pipeline run in cohort mode as described [here](https://gatk.broadinstitute.org/hc/en-us/articles/360035531152--How-to-Call-common-and-rare-germline-copy-number-variants).<br />
<sup>2</sup> Sample file can be found [here](https://raw.githubusercontent.com/nf-core/test-datasets/raredisease/reference/gcnvmodels.tsv) (Note the header 'models' in the sample file).<br />
<sup>3</sup> Output from step 1 of GATK's CNV calling pipeline as described [here](https://gatk.broadinstitute.org/hc/en-us/articles/360035531152--How-to-Call-common-and-rare-germline-copy-number-variants).<br />
<sup>4</sup> All these files can be generated using the germlinecnvcaller tool option in nf-core/createpanelrefs.<br />

##### 7. SNV annotation & Ranking

| Mandatory                     | Optional                                      |
| ----------------------------- | --------------------------------------------- |
| genome<sup>1</sup>            | reduced_penetrance<sup>8</sup>                |
| vcfanno_resources<sup>2</sup> | vcfanno_lua                                   |
| vcfanno_toml<sup>3</sup>      | vep_filters/vep_filters_scout_fmt<sup>9</sup> |
| vep_cache_version             | cadd_resources<sup>10</sup>                   |
| vep_cache<sup>4</sup>         | run_vcfanno_db_sanity_check<sup>11</sup>      |
| gnomad_af<sup>5</sup>         | pre_vep_snv_filter_expression<sup>12</sup>    |
| score_config_snv<sup>6</sup>  |                                               |
| vep_plugin_files<sup>7</sup>  |                                               |

<sup>1</sup>Genome version is used by VEP. You have the option to choose between GRCh37 and GRCh38.<br />
<sup>2</sup>Path to VCF files and their indices used by vcfanno. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/vcfanno_resources.txt).<br />
<sup>3</sup>Path to a vcfanno configuration file. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/vcfanno_config.toml).<br />
<sup>4</sup> VEP caches can be downloaded [here](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html#cache).
VEP plugins may be installed in the cache directory. To supply files required by VEP plugins, use the `vep_plugin_files` parameter. The pLI plugin is **mandatory when annotation is enabled** — a downstream step (`bin/add_most_severe_pli.py`) expects the `pLI_gene_value` field in the VEP output and will crash with an error if it is absent. You can skip annotation entirely with `--skip_subworkflows snv_annotation` (or `mt_annotation`), in which case pLI is not required. The LoFtool plugin is optional at the pipeline level; include it in `vep_plugin_files` only if your `score_config_*` rank model references it.
See example cache [here](https://raw.githubusercontent.com/nf-core/test-datasets/raredisease/reference/vep_cache_and_plugins.tar.gz).<br />
<sup>5</sup> GnomAD VCF files can be downloaded from [here](https://gnomad.broadinstitute.org/downloads). The option `gnomad_af` expects a tab-delimited file with
no header and the following columns: `CHROM POS REF_ALLELE,ALT_ALLELE AF`. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/gnomad_reformated.tab.gz).<br />
<sup>6</sup>Used by GENMOD for ranking the variants. The most severe consequence per variant is determined by GENMOD directly from VEP's `CSQ` annotation during scoring — no separate consequence-ranking file is needed. If your rank model config predates this, set `--genmod_skip_plugin_check true` so a missing `info_key`/`csq_key` degrades that scoring category to a warning instead of aborting the pipeline. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/rank_model_snv.ini).<br />
<sup>7</sup>A CSV file that describes the files used by VEP's named and custom plugins. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/vep_files.csv). <br />
<sup>8</sup>Used by GENMOD while modeling the variants. Contains a list of loci that show [reduced penetrance](https://medlineplus.gov/genetics/understanding/inheritance/penetranceexpressivity/) in people. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/reduced_penetrance.tsv).<br />
<sup>9</sup> This file contains a list of candidate genes (with [HGNC](https://www.genenames.org/) IDs) that is used to split the variants into candidate variants and research variants. Research variants contain all the variants, while candidate variants are a subset of research variants and are associated with candidate genes. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/hgnc.txt). Not required if `--skip_subworkflows generate_clinical_set` is set.<br />
<sup>10</sup>Path to a folder containing cadd annotations. Equivalent of the data/annotations/ folder described [here](https://github.com/kircherlab/CADD-scripts/#manual-installation), and it is used to calculate CADD scores for small indels. <br />
<sup>11</sup>When set to `true`, each vcfanno database file listed in `vcfanno_resources` is checked for records (non-header lines). Any database with zero records is removed from the vcfanno TOML config before annotation runs to prevent vcfanno from crashing on default resource files. Default: `false`.<br />
<sup>12</sup>bcftools view arguments used to filter SNVs before VEP annotation; must include the `--exclude`/`--include` flag itself. Set to an empty string to disable filtering. Set stricter filters to reduce the number of variants processed downstream. Default: `--exclude "INFO/GNOMADAF > 0.70 | INFO/GNOMADAF_grpmax > 0.70"`. The default assumes gnomAD v4 labelling (`GNOMADAF_grpmax`); if your annotation resources still use the gnomAD v2/v3 `GNOMADAF_popmax` field, override this parameter accordingly, otherwise bcftools will error on the undefined `GNOMADAF_grpmax` tag.<br />

:::note
We use CADD only to annotate small indels. To annotate SNVs with precomputed CADD scores, pass the file containing CADD scores as a resource to vcfanno instead. Files containing the precomputed CADD scores for SNVs can be downloaded from [here](https://cadd.gs.washington.edu/download) (download files listed under the description: "All possible SNVs of GRCh3<7/8>/hg3<7/8>")
:::

##### 8. SV annotation & Ranking

| Mandatory                                      | Optional                              |
| ---------------------------------------------- | ------------------------------------- |
| genome                                         | reduced_penetrance                    |
| svdb_query_dbs/svdb_query_bedpedbs<sup>1</sup> | sv_freq_filter_expression<sup>3</sup> |
| vep_cache_version                              | vep_filters/vep_filters_scout_fmt     |
| vep_cache                                      | vep_plugin_files                      |
| score_config_sv<sup>2</sup>                    |                                       |

<sup>1</sup> A CSV file that describes the databases (VCFs or BEDPEs) used by SVDB for annotating structural variants. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/svdb_querydb_files.csv). Information about the column headers can be found [here](https://github.com/J35P312/SVDB#Query).
<sup>2</sup>Used by GENMOD for ranking the variants. The most severe consequence per variant is determined by GENMOD directly from VEP's `CSQ` annotation during scoring — no separate consequence-ranking file is needed. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/rank_model_sv.ini).
<sup>3</sup> A bcftools `-e` expression to filter SVs by population frequency after SVDB query, e.g. `'INFO/gnomad_svAF >= 0.01'`. Supports any INFO field and multiple conditions. Default is `null` (no filter).

VEP annotation of SVs can be skipped with `--skip_tools vep_sv`; SVDB frequency annotation still runs. If `score_config_sv` includes a category that reads VEP's `CSQ` field (e.g. `most_severe_consequence`, see footnote 2 above), GENMOD will fail on the missing annotation unless `--genmod_skip_plugin_check` is also set, which degrades that category to a warning instead of aborting the run.

##### 9. Mitochondrial annotation

Mitochondrial analysis runs automatically for `wgs` and `mito` analysis types. For WES runs, set `--run_mt_for_wes true` to enable it.

| Mandatory         | Optional                          |
| ----------------- | --------------------------------- |
| genome            | run_mt_for_wes<sup>1</sup>        |
| mito_name         | vep_filters/vep_filters_scout_fmt |
| vcfanno_resources | vep_plugin_files                  |
| vcfanno_toml      |                                   |
| vep_cache_version |                                   |
| vep_cache         |                                   |
| score_config_mt   |                                   |

<sup>1</sup>Set to `true` to enable mitochondrial analysis for WES runs. Default is `false`.<br />

##### 10. Mobile element calling

| Mandatory                             | Optional |
| ------------------------------------- | -------- |
| genome                                |          |
| mobile_element_references<sup>1</sup> |          |

<sup>1</sup> A TSV file that describes the references (BEDs) used by RetroSeq for calling mobile elements. Sample file [here](https://raw.githubusercontent.com/nf-core/test-datasets/raredisease/reference/mobile_element_references.tsv)

##### 11. Mobile element annotation

| Mandatory                                   | Optional                          |
| ------------------------------------------- | --------------------------------- |
| genome                                      | vep_filters/vep_filters_scout_fmt |
| mobile_element_svdb_annotations<sup>1</sup> |                                   |
| vep_cache_version                           |                                   |
| vep_cache                                   |                                   |

<sup>1</sup> A CSV file that describes the databases (VCFs) used by SVDB for annotating mobile elements with allele frequencies. Sample file [here](https://github.com/nf-core/test-datasets/blob/raredisease/reference/svdb_querydb_files.csv).

##### 12. Prepare data for CNV visualisation in Gens

Optionally the read data can be prepared for CNV visualization in [Gens](https://github.com/Clinical-Genomics-Lund/gens). You can turn it off it by supplying the option `--skip_tools gens`.

| Mandatory                      | Optional |
| ------------------------------ | -------- |
| gens_pon_female<sup>1</sup>    |          |
| gens_pon_male<sup>1</sup>      |          |
| gens_interval_list<sup>2</sup> |          |
| gens_gnomad_pos<sup>3</sup>    |          |

<sup>1</sup> Instructions on how to generate the panel of normals can be found [here](https://github.com/Clinical-Genomics-Lund/gens?tab=readme-ov-file#create-pon)<br>
<sup>2</sup> Interval list for CollectReadCounts. Instructions on how to generate the interval list file can be found [here](https://github.com/Clinical-Genomics-Lund/gens?tab=readme-ov-file#create-pon)<br>
<sup>3</sup> File containing SNVs to be used for the B-allele frequency calculations. The developers of gens uses SNVs in gnomad with an allele frecuency above 5%.

#### Run the pipeline

You can directly supply the parameters in the command line (CLI) or use a config file from which the pipeline can import the parameters.

##### Direct input in CLI

All of the pipeline parameters listed [here](https://nf-co.re/raredisease/dev/parameters) can be passed using the CLI. For example, you can provide the samplesheet, reference FASTA, and turn off annotations for SNVs and SVs by running,

```
nextflow run nf-core/raredisease \
    -revision dev \
    -profile test,<YOURPROFILE> \
    --input samplesheet.csv \
    --fasta reference.fasta \
    --skip_subworkflows "snv_annotation,sv_annotation" \
    --outdir <OUTDIR>
```

##### Import from a config file (recommended)

To input or change the default parameters, we recommend using a config file instead. Create a config file that contains all the parameters and supply that file as shown below.

```
nextflow run nf-core/raredisease \
    -revision dev \
    -profile test,<YOURPROFILE> \
    -c <YOURCONFIG> \
    --outdir <OUTDIR>
```

A sample config file can be found [here](https://github.com/nf-core/raredisease/blob/dev/conf/test.config).

## Best practices

- **Singularity cache:** If you are using singularity, use the nf-core download command to download images first, before running the pipeline. Define [NXF_SINGULARITY_CACHEDIR](https://nextflow.io/docs/latest/config.html?highlight=nxf_singularity_cachedir#environment-variables) or singularity.cacheDir Nextflow options to store and re-use the images from a central location for future pipeline runs.

- **Save references:** While the pipeline can generate indices for the FASTA and some VCF files when they are not provided, it can be benficial to supply them to the pipeline as it saves computing resources. You can use the `--save_reference` parameter to publish those files, and then update your config file with the paths to these files for your subsequent runs.

- **Update pipeline:** If you would like to update the pipeline code stored in cache, in addition to running the command with `-latest` option, you can also run the command below:

```bash
nextflow pull nf-core/raredisease
```

- **Reproducibility:** Specify a pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since. First, go to the [nf-core/raredisease releases page](https://github.com/nf-core/raredisease/releases) and find the latest pipeline version - numeric only (e.g. `1.3.1`). Then specify this when running the pipeline with `-r`, for example, `-r 1.3.1`. You can switch to another version by changing the number after the `-r` flag. The version number will be logged in reports when you run the pipeline. For example, you can view the version number at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

- **Restart a previous run:** Add `-resume` to your command when restarting a pipeline. Nextflow will use cached results from any pipeline steps where inputs are the same, and resume the run from where it terminated previously. For input to be considered the same, names and the files' contents must be identical. For more info about `-resume`, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html). You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

- **Reusing parameters:** If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> ⚠️ Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources), other infrastructural tweaks (such as output directories), or module arguments (args).
> The above pipeline run specified with a params file in yaml format:

```bash
nextflow run nf-core/raredisease -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

#### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

### Run Sentieon

To use Sentieon you have to:

1. Ensure that Sentieon executable is in path.
2. If necessary, store license information as a secret in Nextflow's local store.
3. Set environmental variable `NXF_ENABLE_SECRETS` to an appropriate value.

To elaborate more on item #2 in the list above, if you are running nf-core/raredisease with Sentieon on AWS or on a local machine and you do not want other users to know your license details, we recommend that you use [Nextflow's secrets feature](https://www.nextflow.io/docs/latest/secrets.html) to pass the that information. To do that run the command below after replacing LICENSE with the value corresponding to your license server (for example, 1.1.1.1:4000)

```
nextflow secrets set SENTIEON_LICENSE_BASE64 <LICENSE>
```

If you are using Nextflow secrets, you have to set the environment variable `NXF_ENABLE_SECRETS` to true. This will see to it that the pipeline can retrieve the secret from Nextflow's secrets store during the pipeline execution. Keep in mind that versions of Nextflow Version 22.09.2-edge and onwards have NXF_ENABLE_SECRETS to true by default. If you are not using secrets set `NXF_ENABLE_SECRETS` to false, but make sure that the environment variable [`SENTIEON_LICENSE`](`NXF_ENABLE_SECRETS`) is set to reflect the value of your license server on your machine.

### Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run Nextflow within a cluster job submitted to your job scheduler (from where it submits more jobs).

### Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```

### Running the pipeline without Internet access

The pipeline and container images can be downloaded using [nf-core tools](https://nf-co.re/docs/usage/offline). For running offline, you of course have to make all the reference data available locally, and specify `--fasta`, etc., see [above](#reference-files-and-parameters).

Contrary to the paragraph about [Nextflow](https://nf-co.re/docs/usage/offline#nextflow) on the page linked above, it is not possible to use the "-all" packaged version of Nextflow for this pipeline. The online version of Nextflow is necessary to support the necessary nextflow plugins. Download instead the file called just `nextflow`. Nextflow will download its dependencies when it is run. Additionally, you need to download the nf-schema plugin explicitly:

```
./nextflow plugin install nf-schema
```

Now you can transfer the `nextflow` binary as well as its directory `$HOME/.nextflow` to the system without Internet access, and use it there. It is necessary to use an explicit version of `nf-schema` offline, or Nextflow will check for the most recent version online. Find the version of nf-schema you downloaded in `$HOME/.nextflow/plugins`, then specify this version for `nf-schema` in your configuration file:

```
plugins {
        // Set the plugin version explicitly, otherwise nextflow will look for the newest version online.
        id 'nf-schema@2.1.1'
}
```

This should go in your Nextflow configuration file, specified with `-c <YOURCONFIG>` when running the pipeline.
