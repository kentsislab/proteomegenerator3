# kentsislab/proteomegenerator3

[![GitHub Actions CI Status](https://github.com/shahcompbio/proteomegenerator3/actions/workflows/ci.yml/badge.svg)](https://github.com/shahcompbio/proteomegenerator3/actions/workflows/ci.yml)
[![GitHub Actions Linting Status](https://github.com/shahcompbio/proteomegenerator3/actions/workflows/linting.yml/badge.svg)](https://github.com/shahcompbio/proteomegenerator3/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/nextflow%20DSL2-%E2%89%A524.04.2-23aa62.svg)](https://www.nextflow.io/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)

## Introduction

![ProteomeGenerator3 pipeline diagram](docs/metromap.svg)

**kentsislab/proteomegenerator3** is a bioinformatics pipeline that can be used to create sample-specific, proteogenomics search databases from long-read RNAseq data. It takes in a samplesheet and aligned long-read RNAseq data as input, performs guided, de novo transcript assembly, ORF prediction, and then produces a protein fasta file suitable for use with computational proteomics search platforms (e.g, Fragpipe, DIA-NN).

<!-- TODO nf-core:
   Complete this sentence with a 2-3 sentence summary of what types of data the pipeline ingests, a brief overview of the
   major pipeline sections and the types of output it produces. You're giving an overview to someone new
   to nf-core here, in 15-20 seconds. For an example, see https://github.com/nf-core/rnaseq/blob/master/README.md#introduction
-->

<!-- TODO nf-core: Include a figure that guides the user through the major workflow steps. Many nf-core
     workflows use the "tube map" design for that. See https://nf-co.re/docs/contributing/design_guidelines#examples for examples.   -->
<!-- TODO nf-core: Fill in short bullet-pointed list of the default steps in the pipeline -->

1. Pre-processing of aligned reads to create transcript read classes with [bambu](https://github.com/GoekeLab/bambu) which can be re-used in future analyses. Optional filtering:
   1. Filtering on MAPQ and read length with [samtools](https://www.htslib.org/)
2. BAM quality control with [Samtools Stats](https://www.htslib.org/), [NanoPlot](https://github.com/wdecoster/NanoPlot), [RSeQC](https://rseqc.sourceforge.net/), and [Picard CollectRnaSeqMetrics](https://broadinstitute.github.io/picard/). Can be run standalone with `--qc_only` or skipped with `--skip_qc`.
3. Transcript assembly, quantification, and filtering with [bambu](https://github.com/GoekeLab/bambu). Option to merge multiple samples into a unified transcriptome.
4. ORF prediction with [Transdecoder](https://github.com/TransDecoder/TransDecoder).
5. Formatting of ORFs into a UniProt-style fasta file which can be used for computational proteomics searchs with [Fragpipe](https://fragpipe.nesvilab.org/), [DIA-NN](https://github.com/vdemichev/DiaNN), [Spectronaut](https://biognosys.com/software/spectronaut/).
6. Concatenation of sample-specific proteome fasta produced in #5 with a UniProt proteome of the user's choice to allow for spectra to compete between non-canonical and canonical proteoforms.
7. Deduplication of sequences and basic statistics with [seqkit](https://bioinf.shenwei.me/seqkit/usage/#quick-guide)
8. MultiQC to collate QC metrics and package versions ([`MultiQC`](http://multiqc.info/))

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/installation) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/usage/introduction#how-to-run-a-pipeline) with `-profile test` before running the workflow on actual data. When using the profile, it will run on a minimal test dataset that can be run in 5-10 minutes on most modern laptops.

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
subject_id,sample_id,sequence_type,filetype,filepath
PATIENT1,SAMPLE1,long_read,bam,/path/to/sample1.bam
PATIENT1,SAMPLE1,long_read,rc_file,/path/to/sample1.rds
PATIENT1,SAMPLE1,fusion,tsv,/path/to/sample1_fusions.tsv
PATIENT1,SAMPLE2,long_read,bam,/path/to/sample2.bam
```

Each row represents a single file associated with a sample. The columns are as follows:

| Column          | Required | Values                              | Description                |
| --------------- | -------- | ----------------------------------- | -------------------------- |
| `subject_id`    | Yes      | String (no spaces)                  | Subject/patient identifier |
| `sample_id`     | Yes      | String (no spaces)                  | Sample identifier          |
| `sequence_type` | Yes      | `long_read`, `short_read`, `fusion` | Data modality              |
| `filetype`      | Yes      | `bam`, `cram`, `rc_file`, `tsv`     | File format                |
| `filepath`      | Yes      | File path                           | Path to the file           |

**Requirements:**

- Every sample MUST have at least one `long_read` + `bam` or `long_read` + `cram` entry
- `cram` entries are automatically converted to BAM before processing; requires `--fasta` to be set
- `rc_file` entries are optional; use with `--skip_preprocessing` flag to speed up runtime by reusing Bambu read classes from previous runs
- `fusion` entries require the `--fusions` flag to be processed
- `short_read` entries require the `--short_reads` flag to be processed

To produce the necessary files, we recommend using the [nf-core/nanoseq](https://nf-co.re/nanoseq/3.1.0/) pipeline for alignment, or [ctat-lr-fusion](https://github.com/TrinityCTAT/CTAT-LR-fusion) for fusion calling.

Now, you can run the pipeline using:

<!-- TODO nf-core: update the following command to include all required parameters for a minimal example -->

```bash
nextflow run kentsislab/proteomegenerator3 -r 1.4.0 \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir <OUTDIR>
```

Where `REF_GENOME` and `REF_GTF` are the reference genome and transcriptome respectively. These can be from GENCODE or Ensembl, but should match the reference used to align the data.

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/usage/getting_started/configuration#custom-configuration-files).

### Additional parameters

To see all optional parameters that could be used with the pipeline and their explanations, use the help menu:

```bash
nextflow run kentsislab/proteomegenerator3 -r 1.4.0 --help
```

This options can be run using flags. For example:

```bash
nextflow run kentsislab/proteomegenerator3 -r 1.4.0 \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir <OUTDIR> \
   --filter_reads
```

Will pre-filter the bam file before transcript assembly is performed on mapq and read length.

As another example, you can skip multi-sample transcript merging and process each sample independently:

```bash
nextflow run kentsislab/proteomegenerator3 -r 1.4.0 \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir <OUTDIR> \
   --skip_multisample
```

To include fusion predictions from ctat-lr-fusion in your proteome database, use the `--fusions` flag:

```bash
nextflow run kentsislab/proteomegenerator3 -r 1.4.0 \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir <OUTDIR> \
   --fusions
```

Note that when using `--fusions`, your samplesheet must include `fusion` + `tsv` entries with paths to ctat-lr-fusion output files. If fusion files are not provided for a sample, the pipeline will automatically skip fusion processing for that sample.

To include short-read RNA-seq data for complementary transcript assembly, use the `--short_reads` flag:

```bash
nextflow run kentsislab/proteomegenerator3 -r 1.4.0 \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir <OUTDIR> \
   --short_reads
```

When using `--short_reads`, your samplesheet should include `short_read` + `bam` entries:

```csv
subject_id,sample_id,sequence_type,filetype,filepath
PATIENT1,SAMPLE1,long_read,bam,/path/to/sample1_longread.bam
PATIENT1,SAMPLE1,short_read,bam,/path/to/sample1_shortread.bam
```

Short-read transcripts are assembled using StringTie and the resulting ORF predictions are merged with long-read (Bambu) predictions in the final proteome database.

### Long-read assembler selection

By default, the pipeline uses [StringTie 3](https://ccb.jhu.edu/software/stringtie/) for long-read transcript assembly. You can select an alternative assembler using the `--long_read_assembler` parameter:

```bash
nextflow run kentsislab/proteomegenerator3 -r 1.4.0 \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir <OUTDIR> \
   --long_read_assembler lraa
```

Available options:

- `stringtie` (default): [StringTie 3](https://ccb.jhu.edu/software/stringtie/) for long-read transcript assembly (uses nascent-aware `-N` mode by default; disable with `--stringtie_nascent false`).
- `bambu`: Guided and de novo transcript assembly with [Bambu](https://github.com/GoekeLab/bambu). Supports multi-sample merging and novel discovery rate (NDR) tuning.
- `lraa`: [LRAA](https://github.com/TrinityCTAT/LRAA) (Long Read Assembly and Annotation) for transcript assembly.

You can also run multiple assemblers simultaneously by providing a comma-separated list:

```bash
nextflow run kentsislab/proteomegenerator3 -r 1.4.0 \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir <OUTDIR> \
   --long_read_assembler bambu,lraa,stringtie
```

When multiple assemblers are selected, assemblies are merged across assemblers with `stringtie --merge` and curated with SQANTI3 (rules-based filtering by default) before ORF prediction.

To run with the latest version, which may not be stable you can use the `-r dev -latest` flags:

```bash
nextflow run kentsislab/proteomegenerator3 -r dev -latest --help
```

I have highlighted the following options here:

1. `filter_reads`: use this flag to pre-filter reads using mapq and read length
2. `mapq`: min mapq for read filtering [default: 20]
3. `read_len`: min read length for read filtering [default: 500]
4. `filter_acc_reads`: filter reads on accessory chromosomes; sometimes causes issues for bambu
5. `skip_preprocessing`: use previously generated bambu read classes
6. `NDR`: modulate bambu's novel discovery rate [default: 0.1]
7. `recommended_NDR`: run bambu with recommended NDR (as determined by bambu's algorithm)
8. `skip_multisample`: skip multi-sample transcript merging and process samples individually
9. `single_best_only`: select only the single best ORF per transcript [default: false]
10. `fusions`: enable processing of fusion predictions from ctat-lr-fusion [default: false]. When enabled, fusion ORFs will be included in the final proteome database. Requires `fusion` + `tsv` entries in samplesheet pointing to ctat-lr-fusion output files.
11. `short_reads`: enable short-read RNA-seq assembly and quantification with StringTie [default: false]. Requires `short_read` + `bam` entries in samplesheet pointing to aligned short-read BAM files. Short-read transcripts are assembled independently and merged with long-read predictions in the final proteome database.
12. `uniprot_proteome`: local path to UniProt proteome for (i) BLAST-based ORF validation in Transdecoder subworkflow and (ii) concatenation of the final proteome fasta file.
13. `UPID`: UniProt proteome ID (UPID) for automated download (if no local path was provided with option #12) [default: UP000005640]
14. `min_orf_len`: minimum ORF length (in amino acids) for Transdecoder [default: 100]
15. `min_lr_cts`: minimum full-length read counts for Bambu transcript filtering [default: 1.0]
16. `min_stringtie_tpm`: minimum TPM for StringTie transcript merging [default: 1.0]
17. `long_read_assembler`: select the long-read transcript assembler [default: stringtie]. Options: `stringtie`, `bambu`, `lraa`.
18. `stringtie_nascent`: enable StringTie 3 nascent-aware mode (`-N`) for long-read assembly [default: true]. Pass `--stringtie_nascent false` to disable.
19. `sqanti3_filter_type`: SQANTI3 transcriptome filtering strategy [default: `rules`]. Options: `rules`, `ml`.
20. `skip_sqanti3`: skip SQANTI3 QC/filter/rescue curation [default: false]
21. `orfs_only`: skip assembly and use pre-computed GTFs from the samplesheet (filetype: `gtf`) for ORF prediction only [default: false]
22. `qc_only`: run only read filtering and QC, skipping assembly and ORF prediction [default: false]
23. `skip_qc`: skip the QC subworkflow (Samtools Stats, NanoPlot, RSeQC, Picard) entirely [default: false]

## Credits

kentsislab/proteomegenerator3 was originally written by Asher Preska Steinberg.

We thank the following people for their extensive assistance in the development of this pipeline:

<!-- TODO nf-core: If applicable, make list of people who have also contributed -->

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](.github/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use kentsislab/proteomegenerator3 for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

<!-- TODO nf-core: Add bibliography of tools and data used in your pipeline -->

If you use kentsislab/proteomegenerator3 for your analysis, please cite our manuscript:

> **End-to-end proteogenomics for discovery of cryptic and non-canonical cancer proteoforms using long-read transcriptomics and multi-dimensional proteomics**
>
> Katarzyna Kulej, Asher Preska Steinberg, Jinxin Zhang, Gabriella Casalena, Eli Havasov, Sohrab P. Shah, Andrew McPherson, Alex Kentsis.
>
> _BioRXiv._ 2025 Aug 28. doi: [10.1101/2025.08.23.671943](https://doi.org/10.1101/2025.08.23.671943).

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
