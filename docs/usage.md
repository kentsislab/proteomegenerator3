# kentsislab/proteomegenerator3: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

<!-- TODO nf-core: Add documentation about anything specific to running your pipeline. For general topics, please point to (and add to) the main nf-core website. -->

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with a header row as shown in the examples below.

```bash
--input '[path to samplesheet file]'
```

### Samplesheet format

The samplesheet uses a long format where each row represents a single file associated with a sample. Multiple samples from the same patient/subject can share a `subject_id`.

```csv title="samplesheet.csv"
subject_id,sample_id,sequence_type,filetype,filepath
PATIENT1,SAMPLE1,long_read,bam,/path/to/sample1.bam
PATIENT1,SAMPLE1,long_read,rc_file,/path/to/sample1.rds
PATIENT1,SAMPLE1,fusion,tsv,/path/to/sample1_fusions.tsv
PATIENT1,SAMPLE2,long_read,cram,/path/to/sample2.cram
```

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

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

## Long-read assembler selection

The pipeline supports three long-read transcript assemblers, selected via the `--long_read_assembler` parameter:

| Assembler   | Description                                                                                                                                                        |
| ----------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `stringtie` | (default) [StringTie 3](https://ccb.jhu.edu/software/stringtie/) long-read mode (nascent-aware `-N` enabled by default; disable with `--stringtie_nascent false`). |
| `bambu`     | Guided and de novo transcript assembly. Supports multi-sample merging, NDR tuning, and read class caching.                                                         |
| `lraa`      | [LRAA](https://github.com/TrinityCTAT/LRAA) for long-read assembly and annotation.                                                                                 |

You can run multiple assemblers simultaneously by providing a comma-separated list (e.g. `bambu,lraa,stringtie`). When multiple assemblers are selected, assemblies are merged across assemblers into a unified transcriptome before ORF prediction.

Example using LRAA:

```bash
nextflow run kentsislab/proteomegenerator3 \
   -profile docker \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir results \
   --long_read_assembler lraa
```

## ORFs-only mode

To skip transcript assembly entirely and use pre-computed GTF files for ORF prediction:

```bash
nextflow run kentsislab/proteomegenerator3 \
   -profile docker \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir results \
   --orfs_only
```

When using `--orfs_only`, your samplesheet must include `gtf` entries with paths to pre-computed GTF files. BAM/CRAM entries are optional: if `long_read` `bam`/`cram` entries are included and `--trim_terminal_exons` is enabled (the default), terminal exons are trimmed against the exact-intron-chain full-length read ends before SQANTI3 curation and ORF prediction.

By default, if multiple GTFs are provided, they are merged into a cohort-level transcriptome before ORF prediction. Use `--skip_multisample` to process each GTF independently.

> [!NOTE]
> Bambu-specific parameters (`--NDR`, `--recommended_NDR`, `--skip_preprocessing`) only apply when `--long_read_assembler bambu` is selected.

## Terminal-exon trimming

StringTie 3 long-read assemblies and multi-sample `stringtie --merge` unions can stretch 5' and 3' terminal exons to the outermost single supporting read. By default (`--trim_terminal_exons true`), whenever `long_read` BAM or CRAM files are provided in the samplesheet, the pipeline trims terminal exons to the [LAPA](https://github.com/mortazavilab/lapa)-like (Çelik & Mortazavi, bioRxiv 2022, [doi:10.1101/2022.11.08.515683](https://doi.org/10.1101/2022.11.08.515683)) 5-bp Gaussian-smoothed mode of exact-intron-chain full-length (FL) read ends prior to SQANTI3 curation and ORF prediction:

- `--trim_terminal_exons` (default: `true`): enable or disable terminal-exon trimming (`--trim_terminal_exons false` to disable)
- `--trim_min_fl_reads` (default: `3`): minimum exact-intron-chain FL reads required to trim a transcript
- `--trim_min_exon_len` (default: `25`): minimum terminal exon length (bp) after trimming
- `--trim_window` (default: `5`): Gaussian smoothing window half-width (bp) for peak calling
- `--trim_std` (default: `1.0`): Gaussian smoothing standard deviation (bp)

Transcripts with fewer than `--trim_min_fl_reads` supporting FL reads (or GTFs supplied in `--orfs_only` mode without corresponding alignments) pass through untrimmed.

## Transcriptome curation (SQANTI3)

By default, the merged and reannotated transcriptome is curated with [SQANTI3](https://github.com/ConesaLab/SQANTI3): isoforms are classified against the reference, likely artifacts are filtered out, and discarded transcripts that match reference annotations are rescued back in.

```bash
nextflow run kentsislab/proteomegenerator3 \
   -profile docker \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir results \
   --sqanti3_filter_type ml
```

Use `--sqanti3_filter_type` to choose the SQANTI3 filter strategy: `'rules'` (rules-based, default) or `'ml'` (machine learning). Use `--skip_sqanti3` to skip curation entirely and use the reannotated GTF directly, or `--skip_union_assembly` to skip the union merge step across assemblers.

## QC-only mode

To run only read filtering and quality control without proceeding to transcript assembly or ORF prediction, use the `--qc_only` flag. This is useful for evaluating data quality before committing to a full pipeline run.

```bash
nextflow run kentsislab/proteomegenerator3 \
   -profile docker \
   --input samplesheet.csv \
   --fasta <REF_GENOME> \
   --gtf <REF_GTF> \
   --outdir results \
   --filter_reads \
   --qc_only
```

QC is performed by the BAM QC subworkflow, which runs Samtools Stats, NanoPlot, RSeQC bamstat, and Picard CollectRnaSeqMetrics on each sample. Results are published under `qc/` and aggregated into the MultiQC report.

To skip QC when running the full pipeline, use `--skip_qc`.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run kentsislab/proteomegenerator3 --input ./samplesheet.csv --outdir ./results --genome GRCh37 -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run kentsislab/proteomegenerator3 -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: './samplesheet.csv'
outdir: './results/'
genome: 'GRCh37'
<...>
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull kentsislab/proteomegenerator3
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [kentsislab/proteomegenerator3 releases page](https://github.com/kentsislab/proteomegenerator3/releases) and find the latest pipeline version - numeric only (eg. `1.4.0`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.4.0`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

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
  - A generic configuration profile to be used with [Charliecloud](https://hpc.github.io/charliecloud/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow ` 24.03.0-edge` or later).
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

To change the resource requests, please see the [max resources](https://nf-co.re/docs/usage/configuration#max-resources) and [tuning workflow resources](https://nf-co.re/docs/usage/configuration#tuning-workflow-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/usage/configuration#updating-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/usage/configuration#customising-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
