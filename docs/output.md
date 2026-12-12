# kentsislab/proteomegenerator3: Output

## Introduction

This document describes the output produced by the pipeline. All paths are relative to the top-level results directory specified with `--outdir`.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Bambu](#bambu) - Read class generation, transcript assembly, and quantification
- [LRAA](#lraa) - Long-read assembly and annotation (alternative assembler)
- [StringTie](#stringtie) - Long-read transcript assembly (alternative assembler)
- [Terminal-exon trimming](#terminal-exon-trimming) - CRAM/BAM-native TSS/TES trimming prior to SQANTI3
- [SQANTI3](#sqanti3) - Transcriptome curation (QC, filtering, and rescue)
- [QC](#qc) - BAM quality control (Samtools Stats, NanoPlot, RSeQC, Picard)
- [Transdecoder](#transdecoder) - ORF prediction
- [Proteome](#proteome) - Final proteome FASTA database with deduplication and statistics
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Bambu

<details markdown="1">
<summary>Output files</summary>

- `bambu/<sample_id>/`
  - `*.rds`: Bambu read class files (can be reused with `--skip_preprocessing` to speed up future runs)
- `bambu/<sample_id>/transcriptome_NDR_<NDR>/`
  - `*.gtf`: Transcript assembly GTF with novel and known transcripts
  - `*_counts_gene.txt`: Gene-level expression quantification
  - `*_counts_transcript.txt`: Transcript-level expression quantification

</details>

[Bambu](https://github.com/GoekeLab/bambu) performs transcript discovery and quantification from long-read RNA-seq data. Read classes are generated from aligned BAM files, then used for guided transcript assembly at the specified Novel Discovery Rate (NDR). When multiple samples are provided (and `--skip_multisample` is not set), transcripts are merged across samples into a unified transcriptome before quantification.

### LRAA

<details markdown="1">
<summary>Output files</summary>

- `lraa/<sample_id>/`
  - `*.gtf`: LRAA transcript assembly GTF
  - `*_quant.txt`: Transcript quantification

</details>

[LRAA](https://github.com/TrinityCTAT/LRAA) (Long Read Assembly and Annotation) is an alternative long-read transcript assembler. Select with `--long_read_assembler lraa`.

### StringTie

<details markdown="1">
<summary>Output files</summary>

- `stringtie/<sample_id>/`
  - `*.gtf`: StringTie transcript assembly GTF
  - `*_quant.txt`: Transcript quantification

</details>

[StringTie 3](https://ccb.jhu.edu/software/stringtie/) long-read mode (with nascent-aware `-N` enabled by default; disable with `--stringtie_nascent false`) is an alternative long-read transcript assembler. Select with `--long_read_assembler stringtie`. Short-read and long-read StringTie outputs are published to separate directories (`stringtie_sr/` and `stringtie_lr/`).

> [!NOTE]
> When multiple assemblers are selected (e.g. `--long_read_assembler bambu,lraa`), assemblies are merged across assemblers via `STRINGTIE_MERGE` in the GTF merge and SQANTI3 curation subworkflow before ORF prediction.

> [!NOTE]
> The GTF re-annotation step (assigning reference IDs to exact-match transcripts and tool-specific prefixes to novel transcripts) uses a Go implementation (`bin/reannotate_gtf.go`) for performance. On large cohort-level assemblies (800K+ transcripts), this completes in seconds rather than hours.

### Terminal-exon trimming

<details markdown="1">
<summary>Output files</summary>

- `transcriptome/trimmed/`
  - `*.trimmed.gtf`: Transcriptome GTF with terminal exons trimmed to the 5-bp Gaussian-smoothed mode of exact-intron-chain full-length read ends
  - `*.trim_terminal_exons.tsv`: Per-transcript trimming report (original and trimmed TSS/TES coordinates, FL read counts, poly(A) read counts, and canonical/12-hexamer PAS flags)

</details>

When `--trim_terminal_exons` is enabled (default: `true`) and long-read BAM/CRAM alignments are supplied, `EXTRACT_FL_READ_ENDS` and `TRIM_GTF_TERMINAL_EXONS` refine terminal exon boundaries prior to SQANTI3 curation and ORF prediction.

### SQANTI3

<details markdown="1">
<summary>Output files</summary>

- `transcriptome/raw/`
  - `stringtie_merge/*.gtf`: Union merged GTF from `stringtie --merge` (when merging across assemblers or cohort GTFs)
  - `*.gtf`: Merged and reannotated transcriptome GTF (pre-SQANTI3)
  - `gffcompare/`: Provenance tracking of which assembler(s) contributed each transcript
- `transcriptome/sqanti3/prefiltered_qc/`
  - `*_classification.txt`: SQANTI3 isoform classification against the reference
  - `*_corrected.gtf` / `*_corrected.fasta`: SQANTI3-corrected transcript models
- `transcriptome/sqanti3/filter/`
  - `*_classification.txt`, `*.gtf`: Filtered classification and GTF with artifacts removed (rules-based by default, or ML; see `--sqanti3_filter_type`)
- `transcriptome/sqanti3/final_transcriptome/`
  - `*.gtf`: Final curated GTF after rescuing discarded reference-matching transcripts
- `transcriptome/sqanti3/final_qc/`
  - `*_classification.txt`: SQANTI3 classification of the final rescued transcriptome (for reporting)

</details>

[SQANTI3](https://github.com/ConesaLab/SQANTI3) curates the merged, reannotated transcriptome by classifying each isoform against the reference, filtering out likely artifacts (`--sqanti3_filter_type rules` by default, or `ml`), and rescuing discarded transcripts that match reference annotations. Use `--skip_sqanti3` to skip curation and use the reannotated GTF directly, or `--skip_union_assembly` to skip the union merge step across assemblers.

### QC

<details markdown="1">
<summary>Output files</summary>

- `qc/samtools/`
  - `*.stats`: Samtools stats output with alignment metrics (mapped reads, error rates, insert sizes, etc.)
- `qc/nanoplot/`
  - `*.NanoPlot-report.html`: Interactive HTML report with read length distributions, quality scores, and throughput plots
  - `*.NanoStats.txt`: Summary statistics in text format (used by MultiQC)
- `qc/rseqc/`
  - `*.bam_stat.txt`: RSeQC BAM statistics including total reads, mapped reads, and mapping quality distribution
- `qc/picard/`
  - `*.rna_metrics`: Picard CollectRnaSeqMetrics output with coverage across gene bodies, percentage of bases in coding/UTR/intronic/intergenic regions

</details>

The BAM QC subworkflow runs on filtered (or unfiltered) BAMs to assess data quality. It sorts and indexes BAMs, then runs four QC tools in parallel. All outputs are collected into the [MultiQC](#multiqc) report. Use `--skip_qc` to skip QC entirely, or `--qc_only` to run only read filtering and QC without proceeding to assembly and ORF prediction.

### Transdecoder

<details markdown="1">
<summary>Output files</summary>

- `transdecoder/NDR_<NDR>/`
  - `*.transdecoder.pep`: Predicted peptide sequences
  - `*.transdecoder.gff3`: ORF predictions in GFF3 format
  - `*.transdecoder.bed`: ORF predictions in BED format

</details>

[Transdecoder](https://github.com/TransDecoder/TransDecoder) identifies candidate coding regions within transcript sequences. ORFs are first identified with `TransDecoder.LongOrfs` (minimum length controlled by `--min_orf_len`), validated via DIAMOND BLAST against a UniProt/SwissProt reference proteome, and then refined with `TransDecoder.Predict`. Use `--single_best_only` to retain only the single best ORF per transcript.

### Proteome

<details markdown="1">
<summary>Output files</summary>

- `proteome/NDR_<NDR>/`
  - `*.proteome.fa`: Final deduplicated proteome FASTA database (UniProt-style headers)
  - `*.proteome.duplicated.detail.txt`: Details of duplicate sequences removed
  - `*.seqkit_stats.tsv`: Sequence statistics for the final proteome (number of sequences, min/max/mean length, etc.)
  - `*_fusion_stats.csv`: Fusion ORF statistics (if `--fusions` is enabled)
  - `*.fasta`: Per-sample FASTA with predicted ORFs formatted for proteomics search tools

</details>

The final proteome database is produced by formatting Transdecoder ORFs into UniProt-style FASTA entries, concatenating with the SwissProt reference proteome, and deduplicating sequences with [SeqKit](https://bioinf.shenwei.me/seqkit/). Proteins are annotated with evidence levels: PE=1 for canonical (known) proteins, PE=2 for novel and fusion proteins. When `--fusions` is enabled, fusion ORFs from ctat-lr-fusion are included. When `--short_reads` is enabled, StringTie-derived ORFs are merged with Bambu-derived ORFs.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://www.nextflow.io/docs/latest/tracing.html) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
