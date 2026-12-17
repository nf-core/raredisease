# nf-core/raredisease: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [nf-core/raredisease: Output](#nf-coreraredisease-output)
  - [Introduction](#introduction)
  - [Pipeline overview](#pipeline-overview)
    - [Alignment](#alignment)
      - [Mapping](#mapping)
        - [Bwa-mem2](#bwa-mem2)
        - [BWA](#bwa)
        - [BWA-MEME](#bwa-meme)
        - [Sentieon bwa mem](#sentieon-bwa-mem)
      - [Duplicate marking](#duplicate-marking)
        - [Picard's MarkDuplicates](#picards-markduplicates)
        - [Sentieon Dedup](#sentieon-dedup)
      - [Subsample mitochondrial alignments](#subsample-mitochondrial-alignments)
    - [Quality control and reporting](#quality-control-and-reporting)
      - [Quality control](#quality-control)
        - [FastQC](#fastqc)
        - [Mosdepth](#mosdepth)
        - [Picard tools](#picard-tools)
        - [Riker multi](#riker-multi)
        - [Chromograph coverage](#chromograph-coverage)
        - [Sention WgsMetricsAlgo](#sention-wgsmetricsalgo)
        - [TIDDIT's cov and UCSC WigToBigWig](#tiddits-cov-and-ucsc-wigtobigwig)
        - [VerifyBamID2](#verifybamid2)
        - [GATK CalculateContamination](#gatk-calculatecontamination)
      - [Reporting](#reporting)
        - [MultiQC](#multiqc)
    - [Variant calling - SNV](#variant-calling---snv)
      - [DeepVariant](#deepvariant)
      - [Sentieon DNAscope](#sentieon-dnascope)
    - [Variant calling - SV](#variant-calling---sv)
      - [Manta](#manta)
      - [TIDDIT sv](#tiddit-sv)
      - [GATK GermlineCNVCaller - CNV calling](#gatk-germlinecnvcaller---cnv-calling)
      - [CNVnator - CNV calling](#cnvnator---cnv-calling)
      - [SVDB merge](#svdb-merge)
    - [Variant calling - repeat expansions](#variant-calling---repeat-expansions)
      - [Expansion Hunter](#expansion-hunter)
      - [Stranger](#stranger)
    - [Annotation - SNV](#annotation---snv)
      - [bcftools roh](#bcftools-roh)
      - [vcfanno](#vcfanno)
      - [CADD](#cadd)
      - [VEP](#vep)
      - [UPD](#upd)
      - [Chromograph](#chromograph)
      - [Rhocall viz](#rhocall-viz)
    - [Annotation - SV](#annotation---sv)
      - [SVDB query](#svdb-query)
      - [VEP](#vep-1)
    - [Mitochondrial analysis](#mitochondrial-analysis)
      - [Alignment and variant calling](#alignment-and-variant-calling)
        - [MT deletion script](#mt-deletion-script)
        - [Saltshaker](#saltshaker)
      - [Annotation](#annotation)
        - [vcfanno](#vcfanno-1)
        - [CADD](#cadd-1)
        - [VEP](#vep-2)
    - [Filtering and ranking](#filtering-and-ranking)
      - [Filter\_vep](#filter_vep)
      - [GENMOD](#genmod)
    - [Mobile element analysis](#mobile-element-analysis)
      - [Calling mobile elements](#calling-mobile-elements)
      - [Annotating mobile elements](#annotating-mobile-elements)
    - [Gens](#gens)
    - [Peddy](#peddy)
    - [Pedigree](#pedigree)
    - [Pipeline information](#pipeline-information)

### Alignment

#### Mapping

##### Bwa-mem2

[Bwa-mem2](https://github.com/bwa-mem2/bwa-mem2) used to map the reads to a reference genome. The aligned reads are coordinate sorted with samtools sort. These files are treated as intermediates and are not placed in the output folder by default.

##### BWA

[BWA](https://github.com/lh3/bwa) used to map the reads to a reference genome. The aligned reads are coordinate sorted with samtools sort. These files are treated as intermediates and are not placed in the output folder by default. It is not the default aligner, but it can be chosen by setting `--aligner` option to bwa.

##### BWA-MEME

[BWA-MEME](https://github.com/kaist-ina/BWA-MEME) used to map the reads to a reference genome. The aligned reads are coordinate sorted with samtools sort. These files are treated as intermediates and are not placed in the output folder by default. It is not the default aligner, but it can be chosen by setting `--aligner` option to bwameme.

##### Sentieon bwa mem

[Sentieon's bwa mem](https://support.sentieon.com/manual/DNAseq_usage/dnaseq/#map-reads-to-reference) is the software accelerated version of the bwa-mem algorithm. It is used to efficiently perform the alignment using BWA. Aligned reads are then coordinate sorted using Sentieon's [sort](https://support.sentieon.com/manual/usages/general/#util-syntax) utility. These files are treated as intermediates and are not placed in the output folder by default. It is not the default aligner, but it can be chosen by setting `--aligner` option to "sentieon".

#### Duplicate marking

##### Picard's MarkDuplicates

[Picard MarkDuplicates](https://broadinstitute.github.io/picard/command-line-overview.html#MarkDuplicates) is used for marking PCR duplicates that can occur during library amplification. This is essential as the presence of such duplicates results in false inflated coverages, which in turn can lead to overly-confident genotyping calls during variant calling. Only reads aligned by Bwa-mem2, bwameme and bwa are processed by this tool. By default, alignment files are published in bam format. To publish cram files instead, use `--save_all_mapped_as_cram` for the full (unfiltered) alignment, or `--save_noalt_mapped_as_cram` for the alt-filtered alignment (requires `--exclude_alt`).

<details markdown="1">
<summary>Output files from Alignment</summary>

- `{outputdir}/alignment/`
  - `*_sorted_md.bam|*_sorted_md.cram`: Full (unfiltered) alignment file. Published as bam by default, or as cram when `--save_all_mapped_as_cram` is set.
  - `*_sorted_md_primary_contigs.cram`: Alt-filtered alignment file in cram format. Published when `--save_noalt_mapped_as_cram` is set (requires `--exclude_alt`). Contains only primary chromosomes (GRCh37: 1-22,X,Y,MT / GRCh38: chr1-chr22,chrX,chrY,chrM).
  - `*.bai|*.crai`: Index of the corresponding bam/cram file.
  - `*.txt`: Text file containing the dedup metrics.
  </details>

##### Sentieon Dedup

[Sentieon Dedup](https://support.sentieon.com/manual/DNAseq_usage/dnaseq/#remove-or-mark-duplicates) is the algorithm used by Sentieon's driver to remove duplicate reads. Only reads aligned by Sentieon's implementation of bwa are processed by this algorithm. By default, alignment files are published in bam format. To publish cram files instead, use `--save_all_mapped_as_cram` for the full (unfiltered) alignment, or `--save_noalt_mapped_as_cram` for the alt-filtered alignment (requires `--exclude_alt`).

<details markdown="1">
<summary>Output files from Alignment</summary>

- `{outputdir}/alignment/`
  - `*_sorted_md.bam|*_sorted_md.cram`: Full (unfiltered) alignment file. Published as bam by default, or as cram when `--save_all_mapped_as_cram` is set.
  - `*_sorted_md_primary_contigs.cram`: Alt-filtered alignment file in cram format. Published when `--save_noalt_mapped_as_cram` is set (requires `--exclude_alt`). Contains only primary chromosomes (GRCh37: 1-22,X,Y,MT / GRCh38: chr1-chr22,chrX,chrY,chrM).
  - `*.bai|*.crai`: Index of the corresponding bam/cram file.
  - `*.metrics`: Text file containing the dedup metrics.
  </details>

#### Subsample mitochondrial alignments

[Samtools view](https://www.htslib.org/doc/samtools-view.html) is used by the pipeline to subsample mitochondrial alignments to a user specified coverage. The file is mainly intended to be used for visualization of MT alignments in IGV. The non-subsampled bam file is used for variant calling and other downstream analysis steps.

<details markdown="1">
<summary>Output files from Alignment</summary>

- `{outputdir}/alignment/`
  - `<sampleid>_mt_subsample.bam`: Alignment file in bam format.
  - `<sampleid>_mt_subsample.bam.bai`: Index of the corresponding bam file.
  </details>

### Quality control and reporting

#### Quality control

##### FastQC

[FastQC](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/) gives general quality metrics about your sequenced reads. It provides information about the quality score distribution across your reads, per base sequence content (%A/T/G/C), adapter contamination and overrepresented sequences. For further reading and documentation see the [FastQC help pages](http://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/).

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/fastqc/{sampleid}_T*/`
  - `*_fastqc.html`: FastQC report containing quality metrics.
  - `*_fastqc.zip`: Zip archive containing the FastQC report, tab-delimited data file and plot images.

</details>

:::note
The FastQC plots displayed in the MultiQC report shows _untrimmed_ reads. They may contain adapter sequence and potentially regions with low quality.
:::

##### Mosdepth

[Mosdepth](https://github.com/brentp/mosdepth) is used to report quality control metrics such as coverage, and GC content from alignment files. The global distribution file, generated by this program is passed to MultiQC for generating the following plots,

- Cumulative coverage distribution
- Coverage distribution
- Average coverage per contig

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/qc_bam/`
  - `<sampleid>_mosdepth.global.dist.txt`: This file contains a cumulative distribution indicating the proportion of total bases that were covered for at least a given coverage value across each chromosome and the whole genome.
  - `<sampleid>_mosdepth.summary.txt`: This file contains summary statistics, such as mean, minimum and maximum coverage per genomic contig.

</details>

##### Picard tools

[Picard's CollectMutipleMetrics, CollectHsMetrics, and CollectWgsMetrics](https://broadinstitute.github.io/picard/) We use Picardtools' CollectWgsMetrics and CollectHsMetrics utilities to calculate metrics about coverage and performance of WGS & WES experiments. In addition to those metrics, we use CollectMultipleMetrics to gather information about alignment summary, insert size, GC content etc., The metrics generated by these three utilites are passed along to MultiQC to generate several plots as well.

:::note
Picard is the default BAM QC engine. Set `--qc_metrics_tool riker` to use Riker instead (see [Riker multi](#riker-multi) below).
:::

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/qc_bam/`
  - `<sampleid>_hsmetrics.CollectHsMetrics.coverage_metrics`:
  - `<sampleid>_multiplemetrics.CollectMultipleMetrics.alignment_summary_metrics`:
  - `<sampleid>_multiplemetrics.CollectMultipleMetrics.base_distribution_by_cycle_metrics`:
  - `<sampleid>_multiplemetrics.CollectMultipleMetrics.insert_size_metrics`:
  - `<sampleid>_multiplemetrics.CollectMultipleMetrics.quality_by_cycle_metrics`:
  - `<sampleid>_multiplemetrics.CollectMultipleMetrics.quality_distribution_metrics`:
  - `<sampleid>_wgsmetrics.CollectWgsMetrics.coverage_metrics`:
  - `<sampleid>_wgsmetrics_y.CollectWgsMetrics.coverage_metrics`:
  </details>

##### Riker multi

[Riker](https://github.com/fulcrumgenomics/riker) is an alternative BAM QC engine that collects alignment, insert-size, GC-bias, WGS coverage, and hybrid-capture metrics in a single `riker multi` call. It is activated by setting `--qc_metrics_tool riker` and replaces the Picard metrics processes. As with the Picard path, when `--aligner sentieon` is used the WGS coverage metrics are still produced by Sentieon WgsMetricsAlgo rather than by Riker. Targeted hybrid-capture metrics (`*.hybcap-metrics.txt`) are produced only when a target BED file is supplied via `--target_bed`. Generated metrics files are forwarded to MultiQC.

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/qc_bam/`
  - `<sampleid>_riker.alignment-metrics.txt`: alignment summary metrics (equivalent to Picard `CollectMultipleMetrics` alignment summary).
  - `<sampleid>_riker.isize-metrics.txt`: insert-size metrics (equivalent to Picard `CollectMultipleMetrics` insert size).
  - `<sampleid>_riker.gcbias-summary.txt`: GC-bias summary metrics.
  - `<sampleid>_riker.base-distribution-by-cycle.txt`: base distribution by cycle metrics.
  - `<sampleid>_riker.mean-quality-by-cycle.txt`: mean quality by cycle metrics.
  - `<sampleid>_riker.quality-score-distribution.txt`: quality score distribution metrics.
  - `<sampleid>_riker.wgs-metrics.txt`: WGS coverage metrics (WGS runs only; equivalent to Picard `CollectWgsMetrics`).
  - `<sampleid>_riker_y.wgs-metrics.txt`: chrY WGS coverage metrics (WGS runs only; a second `riker multi` pass restricted to the chrY intervals, mirroring Picard `CollectWgsMetrics` on chrY). Published only; not forwarded to MultiQC.
  - `<sampleid>_riker.hybcap-metrics.txt`: hybrid-capture metrics (produced whenever a target BED is supplied via `--target_bed`; equivalent to Picard `CollectHsMetrics`).
  </details>

##### Chromograph coverage

[Chromograph](https://github.com/Clinical-Genomics/chromograph) is a python package to create PNG images from genetics data such as BED and WIG files.

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/qc_bam/<sampleid>_chromographcov/*.png` plots showing coverage across chromosomes for each chromosome.
  </details>

##### Sention WgsMetricsAlgo

[Sentieon's WgsMetricsAlgo](https://support.sentieon.com/manual/usages/general/) is the Sentieon's equivalent of Picard's CollectWgsMetrics.

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/qc_bam/`
  - `<sampleid>_wgsmetrics.txt`:
  </details>

##### TIDDIT's cov and UCSC WigToBigWig

[TIDDIT's cov](https://github.com/J35P312/) is used to analyse the read depth of a bam file and generates a coverage report in wig format. This file is later passed to [UCSC WigToBigWig](https://genome.ucsc.edu/goldenPath/help/bigWig.html) to convert the file into a bigwig.

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/qc_bam/`
  - `<sampleid>_tidditcov.wig`:
  - `<sampleid>.bw`:
    </details>

##### VerifyBamID2

[VerifyBamID2](https://github.com/Griffan/VerifyBamID) is used to analyse a bam file and generates a contamination report. The pipeline will only generate the following files when the parameters `verifybamid_svd_bed`, `verifybamid_svd_mu`, and `verifybamid_svd_ud` are provided. It can be skipped explicitly via `--skip_tools verifybamid`.

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/contamination/verifybamid/`
  - `<sampleid>.selfSM`:
  - `<sampleid>.Ancestry`:
    </details>

##### GATK CalculateContamination

[GATK GetPileupSummaries](https://gatk.broadinstitute.org/hc/en-us/articles/30332036200731-GetPileupSummaries) summarises read support for a set of known variant sites to enable downstream contamination estimation. [GATK CalculateContamination](https://gatk.broadinstitute.org/hc/en-us/articles/30332023942555-CalculateContamination) then estimates the fraction of reads originating from cross-sample contamination. This step requires providing `--contamination_sites` (a VCF of common variants) and is skippable via `--skip_tools gatkcontamination`. Results are reported in MultiQC with color-coded thresholds.

<details markdown="1">
<summary>Output files</summary>

- `{outputdir}/contamination/gatk/`
  - `<sample_id>.contamination.table`: table containing the estimated contamination fraction and confidence interval for each sample.
  - `<sample_id>.pileups.table`: table containing the pileup counts at known variant sites used as input to contamination estimation.

</details>

#### Reporting

##### MultiQC

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

### Variant calling - SNV

> **NB**: This section is skipped if a precalled SNV VCF is supplied in the samplesheet (see [Samplesheet for VCF file input](usage.md#samplesheet-for-vcf-file-input)); the supplied VCF is used directly for annotation instead, and no `call_snv/genome` output is produced.

#### DeepVariant

[DeepVariant](https://github.com/google/deepvariant) is a deep learning-based variant caller that takes aligned reads, produces pileup image tensors from them, classifies each tensor using a convolutional neural network and finally reports the results in a standard VCF or gVCF file. Variant calls generated by DeepVariant are joint genotyped using [GLnexus](https://github.com/dnanexus-rnd/GLnexus), and then normalized using bcftools norm. Only the normalized vcfs are placed in the output folder by default.

`bcftools norm` always left-aligns indels; whether it also decomposes multiallelic sites into biallelic records (`--multiallelics -both`) is controlled by `--normalize_multiallelics`, which defaults to `true` (current behavior).

For male samples the sex chromosomes are called as haploid (`--haploid_contigs`). The sex used is the samplesheet `sex`, or the ngs-bits `SampleGender` estimate when `--sex_source` is `auto`/`estimated` (see [Estimated sex](usage.md#estimated-sex)).

> **NB**: In case you are running the separate mitochondrial analysis, mitochondrial calls are filtered from the normalized vcfs before they are published using GATK SelectVariants.

<details markdown="1">
<summary>Output files</summary>

- `call_snv/genome`
  - `<case_id>_snv.vcf.gz`: normalized vcf file containing no MT variants.
  - `<case_id>_snv.vcf.gz.tbi`: index of the vcf file containing no MT variants.

</details>

#### Sentieon DNAscope

The pipeline performs variant calling using [Sentieon DNAscope](https://support.sentieon.com/manual/DNAscope_usage/dnascope/) with a machine learning model. This approach identifies the candidate sites with a higher accuracy, and calculates genotypes for each sample at that site. These files are treated as intermediates and are not placed in the output folder by default. DNAscope is not run by default. To use DNAscope instead of DeepVariant, set `--variant_caller` to sentieon.

DNAscope produces a gVCF for each sample, and the DNAscope machine learning model is applied to each gVCF with DNAModelApply. The gVCFs from all samples in a case are then joint genotyped together with [Sentieon GVCFtyper](https://support.sentieon.com/manual/usages/general/#gvcftyper-algorithm), following the [DNAscope ML application note](https://support.sentieon.com/appnotes/dnascope_ml/).

DNAModelApply sets a sample's genotype to 0/0 when the model's hom-ref probability (`FORMAT/ML[0]`) is the most likely. Before joint genotyping, biallelic 0/0 calls with `FORMAT/ML[0]` less than or equal to `--ml_prob_threshold` (default `0.70`) are rescued to the most likely non-reference genotype; set `--skip_ml_rescue` to disable this. Sites where all samples end up 0/0 are not emitted by GVCFtyper, and only calls with QUAL ≥ 30 are emitted, so no separate filtering step is applied.

As with DeepVariant, the resulting calls are normalized with `bcftools norm`; `--normalize_multiallelics` (default `true`) controls whether multiallelic sites are additionally decomposed into biallelic records.

<details markdown="1">
<summary>Output files</summary>

- `call_snv/genome`
  - `<case_id>_snv.vcf.gz`: normalized vcf file containing no MT variants.
  - `<case_id>_snv.vcf.gz.tbi`: index of the vcf file containing no MT variants.

</details>

### Variant calling - SV

> **NB**: This section is skipped if a precalled SV VCF is supplied in the samplesheet (see [Samplesheet for VCF file input](usage.md#samplesheet-for-vcf-file-input)); the supplied VCF is used directly for annotation instead, and no `call_sv/genome` output is produced.

#### Manta

[Manta](https://github.com/Illumina/manta) calls structural variants (SVs) and indels from mapped paired-end sequencing reads. It combines paired and split-read evidence during SV discovery and scoring to improve accuracy, but does not require split-reads or successful breakpoint assemblies to report a variant in cases where there is strong evidence otherwise. Output vcf files are treated as intermediates and are not placed in the output folder.

#### TIDDIT sv

[TIDDIT's sv](https://github.com/SciLifeLab/TIDDIT) is used to identify chromosomal rearrangements using sequencing data. TIDDIT identifies intra and inter-chromosomal translocations, deletions, tandem-duplications and inversions, using supplementary alignments as well as discordant pairs. TIDDIT searches for discordant reads and split reads (supplementary alignments). Output vcf files are treated as intermediates and are not placed in the output folder.

#### GATK GermlineCNVCaller - CNV calling

[GATK GermlineCNVCaller](https://github.com/broadinstitute/gatk) is used to identify copy number variants in germline samples given their read counts and a model describing a sample's ploidy. Output vcf files are treated as intermediates and are not placed in the output folder.

#### CNVnator - CNV calling

[CNVnator](https://github.com/abyzovlab/CNVnator) is used to identify copy number variants in germline samples given a bam file. Output vcf files are treated as intermediates and are not placed in the output folder.

#### SVDB merge

[SVDB merge](https://github.com/J35P312/SVDB#merge) is used to merge the variant calls from Manta, TIDDIT, CNVnator, and GATK's GermlineCNVCaller — each included only if not disabled via `--skip_tools` (`manta`, `tiddit`, `cnvnator`, `germlinecnvcaller`); TIDDIT and CNVnator only run for WGS regardless of `skip_tools`. Output files are published in the output folder.

After merging, SVs can optionally be filtered by size using `--sv_size_threshold` (bp). This applies uniformly across all callers (including mitochondrial calls), e.g. `--sv_size_threshold 1000000` removes SVs larger than 1 Mb. When not set, no size filtering is applied.

<details markdown="1">
<summary>Output files</summary>

- `call_sv/genome`
  - `<case_id>_sv_merge.vcf.gz`: file containing the merged variant calls (default). As of version 2.3.0, this file also contains mitochondrial structural variants.
  - `<case_id>_sv_merge.vcf.gz.tbi`: index of the file containing the merged variant calls.
  - `<case_id>_sv_sizefiltered.vcf.gz`: file containing the merged variant calls with large SVs removed (published instead of `<case_id>_sv_merge.vcf.gz` when `--sv_size_threshold` is set).
  - `<case_id>_sv_sizefiltered.vcf.gz.tbi`: index of the size-filtered file.

</details>

### Variant calling - repeat expansions

#### Expansion Hunter

> **NB**: This section is skipped if a precalled repeat-expansion VCF is supplied in the samplesheet (see [Samplesheet for VCF file input](usage.md#samplesheet-for-vcf-file-input)); the supplied VCF is used directly for Stranger annotation instead, and no ExpansionHunter output is produced.

[Expansion Hunter](https://github.com/Illumina/ExpansionHunter) aims to estimate sizes of repeat sequences by performing a targeted search through alignments that span, flank, and are fully contained in each repeat. The files generated are ready to be used with [REViewer](https://github.com/Illumina/REViewer).

ExpansionHunter is run per sample with `--sex` set from the samplesheet `sex`, or from the ngs-bits `SampleGender` estimate when `--sex_source` is `auto`/`estimated` (see [Estimated sex](usage.md#estimated-sex)); this determines the ploidy used for repeat loci on the sex chromosomes.

The optional `--filter_expansionhunter` parameter takes a bcftools `-e` expression used to exclude repeat expansion calls before the per-case merge, e.g. `'INFO/REPID="HTT" || INFO/REPID~"^HTT_"'` to remove HTT (Huntington's disease) records. This only affects the merged, Stranger-annotated output below; the per-sample `<sample_id>_repeat_expansion.vcf` file is unfiltered.

Before merging, calls are also normalized with `bcftools norm`; `--normalize_multiallelics` (default `true`, shared with SNV calling) controls whether multiallelic sites are decomposed into biallelic records.

<details markdown="1">
<summary>Output files</summary>

- `repeat_expansions/`
  - `<sample_id>_repeat_expansion.vcf`: file containing variant calls.
  - `<sample_id>_exphunter_sorted.bam`: A BAMlet containing alignments of reads that overlap or located in close proximity to each variant identified by ExpansionHunter
  - `<sample_id>_exphunter_sorted.bam.bai`: Index of the BAMlet file

</details>

#### Stranger

[Stranger](https://github.com/Clinical-Genomics/stranger) annotates output files from Expansion Hunter with the pathologic implications of the repeat sizes.

<details markdown="1">
<summary>Output files</summary>

- `repeat_expansions/`
  - `<case_id>_repeat_expansion_stranger.vcf.gz`: file containing variant calls.
  - `<case_id>_repeat_expansion_stranger.vcf.gz.tbi`: index of the file containing variant calls.

</details>

### Annotation - SNV

#### bcftools roh

[bcftools roh](https://samtools.github.io/bcftools/bcftools.html#roh) is a program for detecting runs of homo/autozygosity.from only bi-allelic sites. The output files are not published in the output folder, and is passed to vcfanno for further annotation.

:::note
In the case of running a quattro, i.e. two affected children and their parents, only one of the probands will be used for annotating regions of homozygosity. This is a known limitation that we are hoping to solve in a future release.
:::

#### vcfanno

[vcfanno](https://github.com/brentp/vcfanno) allows you to quickly annotate your VCF with any number of INFO fields from any number of VCFs. It uses a simple configuration file to allow the user to specify the source annotation files and fields and how they will be added to the info of the query VCF. Values are pulled by name from the INFO field with special-cases of ID and FILTER to pull from those VCF columns. The output files are not published in the output folder, and is passed to CADD and/or VEP for further annotation.

We recommend using vcfanno to annotate SNVs with precomputed CADD scores (files can be downloaded from [here](https://cadd.gs.washington.edu/download)).

#### CADD

[CADD](https://cadd.gs.washington.edu/) is a tool for scoring the deleteriousness of single nucleotide variants as well as insertion/deletions variants in the human genome. In nf-core/raredisease, SNVs can be annotated with precomputed CADD scores using vcfanno. However, for small indels they will be calculated on the fly by CADD. The output files are not published in the output folder, and is passed to VEP for further annotation.

#### VEP

[VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) determines the effect of your variants on genes, transcripts, and protein sequence, as well as regulatory regions. We recommend annotating with the following plugins:

- LoFtool
- pLI
- SpliceAI
- MaxEntScan

Based on VEP annotations, a custom script used by the pipeline further annotates each record with pli scores. The most severe consequence per variant is determined by GENMOD directly from VEP's `CSQ` annotation during scoring, rather than being pre-computed here.

> **NB**: Output files described below do not include mitochondrial annotations only if --skip_subworklows includes mt_annotation.

<details markdown="1">
<summary>Output files</summary>

- `annotate_snv/genome`
  - `<case_id>_<rhocall_vcfanno|vcfanno>_filter_<cadd_vep|vep>.vcf.gz`: file containing bcftools roh, vcfanno, cadd and vep annotations.
  - `<case_id>_<rhocall_vcfanno|vcfanno>_filter_<cadd_vep|vep>.vcf.gz.tbi`: index of the file containing bcftools roh, vcfanno, cadd and vep annotations.

</details>

#### UPD

[UPD](https://github.com/bjhall/upd) calls regions of uniparental disomy from germline exome/wgs trios. Output from UPD is passed to chromograph for making plots, and converted to the indexed bigBed format for browsing in IGV.

<details markdown="1">
<summary>Output files</summary>

- `annotate_snv/genome/upd/`
  - `<upd_child>_upd_sites.bigBed`: bigBed file with upd sites, for loading into a genome browser.
  - `<upd_child>_upd_regions.bigBed`: bigBed file with upd regions, for loading into a genome browser.

</details>

#### Chromograph

[Chromograph](https://github.com/Clinical-Genomics/chromograph) is a python package to create PNG images from genetics data such as BED and WIG files.

<details markdown="1">
<summary>Output files</summary>

- `annotate_snv/genome/*sites_chromograph`
  - `<sample_id>_rohann_vcfanno_upd_sites_<chr#>.png`: file containing a plot showing upd sites across chromosomes.
- `annotate_snv/genome/*regions_chromograph`
  - `<sample_id>_rohann_vcfanno_upd_regions_<chr#>.png`: file containing a plot showing upd regions across chromosomes.
- `annotate_snv/genome/*autozyg_chromograph`
  - `<sample_id>_rhocallviz_<chr#>.png`: file containing a plot showing regions of autozygosity across chromosomes.

</details>

#### Rhocall viz

[Rhocall viz](https://github.com/dnil/rhocall) plots binned zygosity and RHO-regions.

<details markdown="1">
<summary>Output files</summary>

- `annotate_snv/genome/<sample_id>_rhocallviz/<sample_id>_rhocallviz.bed`: file containing regions of homozygosity in bed format.
- `annotate_snv/genome/<sample_id>_rhocallviz/<sample_id>_rhocallviz.wig`: file containing the fraction of homozygous SNPs in wig format.
- `annotate_snv/genome/<sample_id>_rhocallviz/<sample_id>_rhocallviz.bw`: file containing the fraction of homozygous SNPs in bigwig format.

</details>

### Annotation - SV

#### SVDB query

[SVDB query](https://github.com/J35P312/SVDB#Query) allows you to quickly annotate your VCF with data from one or more structural variant databases. The output files are not published in the output folder, and is passed to vep for further annotation.

After SVDB query, SVs can optionally be filtered by population frequency using `--sv_freq_filter_expression`, a bcftools `-e` expression, e.g. `'INFO/gnomad_svAF >= 0.01'` to remove SVs with a gnomAD SV allele frequency of 1% or higher. Multiple conditions can be combined, e.g. `'INFO/gnomad_svAF >= 0.01 || INFO/clinvar_pathogenicFrq >= 0.01'`. When not set, no frequency filtering is applied.

#### VEP

[VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) determines the effect of your variants on genes, transcripts, and protein sequence, as well as regulatory regions. We recommend annotating with pLI plugin, along with any other custom plugins you may want too use. Based on VEP annotations, a custom script used by the pipeline further annotates each record with pli scores. The most severe consequence per variant is determined by GENMOD directly from VEP's `CSQ` annotation during scoring, rather than being pre-computed here.

VEP annotation of SVs can be disabled with `--skip_tools vep_sv`; SVDB frequency annotation still runs and feeds annotation/ranking directly. See [usage docs](usage.md#8-sv-annotation--ranking) for the `score_config_sv`/`genmod_skip_plugin_check` interaction this has.

<details markdown="1">
<summary>Output files</summary>

- `annotate_sv/`
  - `<case_id>_svdbquery_vep.vcf.gz`: file containing svdb query, and vep annotations. If `vep_sv` is in `--skip_tools`, this file (named `<case_id>_view.vcf.gz` instead) contains the SVDB-annotated, unfiltered-by-VEP calls.
  - `<case_id>_svdbquery_vep.vcf.gz.tbi`: index of the file containing bcftools roh, vcfanno, and vep annotations.
  - `<case_id>_svdbquery_vep_summary.html`: vep summary. Not produced when `vep_sv` is in `--skip_tools`.

</details>

### Mitochondrial analysis

Mitochondrial analysis is run by default. If you want to turn off annotations set `--skip_subworkflows mt_annotation`.

#### Alignment and variant calling

> **NB**: This step is skipped if a precalled MT VCF is supplied in the samplesheet (see [Samplesheet for VCF file input](usage.md#samplesheet-for-vcf-file-input)); the supplied VCF is used directly for annotation instead, and no `call_snv/mitochondria` output is produced.

[Alignment and variant calling - GATK Mitochondrial short variant discovery pipeline](https://gatk.broadinstitute.org/hc/en-us/articles/4403870837275-Mitochondrial-short-variant-discovery-SNVs-Indels-) The mitochondrial genome poses several challenges to the identification and understanding of somatic variants. The circularity of the mitochondrial genome means that the breakpoint in the reference genome is at an arbitrary position in the non-coding control region, creating a challenge in analyzing variation. Additionally, insertions of mitochondrial DNA into the nuclear genome (NuMTs) complicate the mapping of the mitochondrial genome and the distinction between NuMTs and the mitochondrial contig of interest. Lastly, mitochondrial variants often have very low heteroplasmy. Such low allele fraction (AF) variants can thus be mistaken for inherent sequencer noise.

The pipeline for mitochondrial variant discovery, using Mutect2, uses a high sensitivity to low AF and separate alignments using opposite genome breakpoints to allow for the tracing of lineages of rare mitochondrial variants.

Only PASS calls are kept in each sample. In cases with more than one sample this happens before the samples are merged, so a filtered call in one sample can neither remove a site in another sample nor make a filtered call appear as PASS. For these multi-sample cases, after merging and splitting multiallelic sites, only sites where an affected sample (phenotype `2`) carries a non-reference genotype are retained, since mitochondrial DNA is maternally inherited and variants seen only in unaffected relatives (e.g. the father) are not informative for the proband. If no sample in the case is affected, this last filter is skipped.

- `call_snv/mitochondria`
  - `<case_id>_mitochondria.vcf.gz`: normalized vcf file containing MT variants.
  - `<case_id>_mitochondria.vcf.gz.tbi`: index of the vcf file containing MT variants.

##### MT deletion script

[MT deletion script](https://github.com/dnil/mitosign/blob/master/run_mt_del_check.sh) lists the fraction of mitochondrially aligning read pairs (per 1000) that appear discordant, as defined by an insert size of more than 1.2 kb (and less than 15 kb due to the circular nature of the genome) using samtools.

- `call_sv`
  - `<sample_id>_mitochondria_deletions.txt`: file containing deletions.

##### Saltshaker

[MitoSAlt](https://mitosalt.sourceforge.io/) allows the detection and quantification of mtDNA strucutral variants.
[Saltshaker](https://gitlab.com/genomedx/annotation/saltshaker) allows for downstream clustering and classification of mtDNA strucutral variants. Called variants are combined with structural variants called in the nuclear genome.

- `call_sv`
  - `<case_id>.saltshaker_classify.html`: report containing case-level classification of mitochondrial deletions. Only created when MitoSAlt finds at least one cluster.
  - `<sample_id>.saltshaker.png`: circos plot. Only created when MitoSAlt finds at least one cluster.

#### Annotation

##### vcfanno

[vcfanno](https://github.com/brentp/vcfanno) allows you to quickly annotate your VCF with any number of INFO fields from any number of VCFs. It uses a simple conf file to allow the user to specify the source annotation files and fields and how they will be added to the info of the query VCF. Values are pulled by name from the INFO field with special-cases of ID and FILTER to pull from those VCF columns. The output files are not published in the output folder, and is passed to vep for further annotation.

We recommend using vcfanno to annotate SNVs with precomputed CADD scores (files can be downloaded from [here](https://cadd.gs.washington.edu/download)).

##### CADD

[CADD](https://cadd.gs.washington.edu/) is a tool for scoring the deleteriousness of single nucleotide variants as well as insertion/deletions variants in the human genome. In nf-core/raredisease, SNVs can be annotated with precomputed CADD scores using vcfanno. However, for small indels they will be calculated on the fly by CADD. The output files are not published in the output folder, and is passed to VEP for further annotation.

##### VEP

[VEP](https://www.ensembl.org/info/docs/tools/vep/index.html) determines the effect of your variants on genes, transcripts, and protein sequence, as well as regulatory regions.

<details markdown="1">
<summary>Output files</summary>

- `annotate_snv/mitochondria`
  - `<case_id>_mitochondria_vcfanno_<cadd_vep|vep>.vcf.gz`: file containing mitochondrial annotations.
  - `<case_id>_mitochondria_vcfanno_<cadd_vep|vep>.vcf.gz.tbi`: index of the file containing mitochondrial annotations.

</details>

### Filtering and ranking

#### Filter_vep

[filter_vep from VEP](https://www.ensembl.org/info/docs/tools/vep/script/vep_filter.html) is used to subset the variants based on a list of HGNC ID:s. Typical use case is that you want to filter your results to only include variants in a predefined set of clinically relevant genes. This step is optional and can be disabled by using the flag `--skip_subworkflows generate_clinical_set`. You will always get the complete VCF together with the clinical VCF.

#### GENMOD

[GENMOD](https://github.com/Clinical-Genomics/genmod) is a simple to use command line tool for annotating and analyzing genomic variations in the VCF file format. GENMOD can annotate genetic patterns of inheritance in vcf files with single or multiple families of arbitrary size. Each variant will be assigned a predicted pathogenicity score. The score will be given both as a raw score and a normalized score with values between 0 and 1. The tags in the INFO field are `RankScore` and `RankScoreNormalized`. The score can be configured to fit your annotations and preferences by modifying the score config file.

<details markdown="1">
<summary>Output files</summary>

- `rank_and_filter/`
  - `<case_id>_mt_ranked_clinical.vcf.gz`: file containing clinically relevant mitochondrial SNVs, and only contains variants less than 5%VAF by default.
  - `<case_id>_mt_ranked_clinical.vcf.gz.tbi`: index of the file containing clinically relevant mitochondrial SNVs.
  - `<case_id>_mt_ranked_research.vcf.gz`: file containing mitochondrial SNV annotations with their rank scores.
  - `<case_id>_mt_ranked_research.vcf.gz.tbi`: index of the file containing mitochondrial SNV annotations with their rank scores.
  - `<case_id>_snv_ranked_clinical.vcf.gz`: file containing clinically relevant SNVs (does not include mitochondrial variants).
  - `<case_id>_snv_ranked_clinical.vcf.gz.tbi`: index of the file containing clinically relevant SNVs.
  - `<case_id>_snv_ranked_research.vcf.gz`: file containing SNV annotations with their rank scores (does not include mitochondrial variants).
  - `<case_id>_snv_ranked_research.vcf.gz.tbi`: index of the file containing SNV annotations with their rank scores.
  - `<case_id>_sv_ranked_clinical.vcf.gz`: file containing clinically relevant SVs (includes mitochondrial variants).
  - `<case_id>_sv_ranked_clinical.vcf.gz.tbi`: index of the file containing clinically relevant SVs.
  - `<case_id>_sv_ranked_research.vcf.gz`: file containing SV annotations with their rank scores (includes mitochondrial variants).
  - `<case_id>_sv_ranked_resarch.vcf.gz.tbi`: index of the file containing SV annotations with their rank scores.

</details>

### Mobile element analysis

#### Calling mobile elements

> **NB**: This section is skipped if a precalled ME VCF is supplied in the samplesheet (see [Samplesheet for VCF file input](usage.md#samplesheet-for-vcf-file-input)); the supplied VCF is used directly for annotation instead, and no `call_mobile_elements/` output is produced.

Mobile elements are identified from the bam file using [RetroSeq](https://github.com/tk2/RetroSeq) and the indiviual calls are merged to case VCF using SVDB.

<details markdown="1">
<summary>Output files</summary>

- `call_mobile_elements/`
  - `<case_id>_mobile_elements.vcf.gz`: file containing mobile elements.
  - `<case_id>_mobile_elements.vcf.gz.tbi`: index of the file containing mobile elements.

</details>

#### Annotating mobile elements

The mobile elements are annotated with allele frequencies and allele counts using SVDB. These annotation files needed are preferably produced from a representative population. Further annoation is done using VEP and the resulting VCF is filtered using bcftools. The default filter is to only keep elements with `PASS` in the filter column but if no other post-processing is done we reccomend supplementing with an exclude expression based on population allele frequencies. The filtering key is dependent on the annotation files used but an example expression could look like this: `--exclude 'INFO/swegen_sva_FRQ > 0.1'`. If a list of HGNC id's have been supplied with the option `--vep_filters`, variants matching those id's will be presented in a seperate file using [filter_vep from VEP](https://www.ensembl.org/info/docs/tools/vep/script/vep_filter.html). This option can be disabled using the flag `--skip_subworkflows generate_clinical_set`. A VCF corresponding to the complete set of variants will also be produced.

<details markdown="1">
<summary>Output files</summary>

- `rank_and_filter/`
  - `<case_id>_mobile_elements_annotated_research.vcf.gz`: VCF containting the complete set of annotated mobile elements.
  - `<case_id>_mobile_elements_annotated_research.vcf.gz.tbi`: Index for VCF containting the complete set of annotated mobile elements.
  - `<case_id>_mobile_elements_annotated_clinical.vcf.gz`: VCF containing selected annotated mobile elements.
  - `<case_id>_mobile_elements_annotated_clincial.vcf.gz.tbi`: Index for VCF containing selected annotated mobile elements.

</details>

### Gens

The sequencing data can be prepared for visualization of CNVs in [Gens](https://github.com/Clinical-Genomics-Lund/gens). You can turn it off by supplying the option `--skip_tools gens`. You can read more about how to setup Gens [here](https://github.com/Clinical-Genomics-Lund/gens).

Read counts are denoised against the female or male panel of normals (`gens_pon_female`/`gens_pon_male`) according to the sample's sex — the samplesheet `sex`, or the ngs-bits `SampleGender` estimate when `--sex_source` is `auto`/`estimated` (see [Estimated sex](usage.md#estimated-sex)).

<details markdown="1">
<summary>Output files</summary>

- `gens/`
  - `<sample_id>_gens.baf.bed.gz`: contains sample b-allele frequencies in bed format.
  - `<sample_id>_gens.baf.bed.gz.tbi`: index of the \*baf.bed.gz file.
  - `<sample_id>_gens.cov.bed.gz`: contains sample coverage in bed format.
  - `<sample_id>_gens.cov.bed.gz.tbi`: index of the \*cov.bed.gz file.

</details>

### Peddy

[Peddy](https://github.com/brentp/peddy) compares familial-relationships and sexes as reported in a PED file with those inferred from a VCF.

<details markdown="1">
<summary>Output files</summary>

- `peddy/`
  - `*.het_check.csv`: CSV file containing heterozygosity check results — rate of het calls, allele-balance at het calls, mean and median depth, and a PCA projection onto 1000 Genomes.
  - `*.het_check.png`: PNG plot of heterozygosity check results — rate of het calls, allele-balance at het calls, mean and median depth, and a PCA projection onto 1000 Genomes.
  - `*.html`: interactive HTML report with plots for sex check (HET rate on chrX), depth and heterozygosity, and pedigree relatedness, plus an interactive pedigree table.
  - `*.ped_check.csv`: CSV file containing pedigree check results — pairwise relatedness statistics comparing reported vs. inferred relationships.
  - `*.ped_check.png`: PNG plot of pedigree check results — comparison between reported and inferred relatedness.
  - `*.ped_check.rel-difference.csv`: CSV file with the comparison between inferred and reported relatedness for sample pairs where they differ.
  - `*.peddy.ped`: extended PED file augmented with key columns from the het-check and sex-check results.
  - `*.sex_check.csv`: CSV file with sex check results — comparison between the sex reported in the PED file and that inferred from genotypes on the non-PAR regions of the X chromosome.
  - `*.sex_check.png`: PNG plot of sex check results — comparison between reported and inferred sex.
  - `*.vs.html`: interactive scatter plot of observed vs. expected (pedigree-reported) relatedness for all sample pairs.

</details>

### Pedigree

The pipeline generates a PED file from the input samplesheet using an internal helper module. This file encodes the family structure (sample IDs, sex, and affected status) and is used as input to Peddy and Somalier. Its `sex` column is always the samplesheet value, regardless of `--sex_source`, so the Peddy/Somalier sex checks keep comparing the declared sex against the data.

GENMOD reads a second PED file instead, built the same way but with `sex` resolved according to `--sex_source` (see [Estimated sex](usage.md#estimated-sex)) — this lets its X-linked inheritance models apply to samples whose samplesheet sex was `0` or `other`. If a parent's resolved sex would contradict their role in the pedigree (e.g. a father resolved to `female`), the declared sex is kept instead and a warning is logged; this does **not** fail the run.

<details markdown="1">
<summary>Output files</summary>

- `pedigree/`
  - `*.ped`: PED file describing the family structure of the case, derived from the input samplesheet.
  - `*_resolved.ped`: Same file, but with `sex` resolved according to `--sex_source`; used by GENMOD only (see [Estimated sex](usage.md#estimated-sex)).

</details>

### Pipeline information

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>
