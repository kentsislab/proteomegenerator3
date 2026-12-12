# kentsislab/proteomegenerator3: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [1.5.0] - 2026-12-11

### Added

- CRAM/BAM-native terminal-exon TSS/TES trimming (`EXTRACT_FL_READ_ENDS` + `TRIM_GTF_TERMINAL_EXONS`) running before SQANTI3 curation and ORF prediction when `--trim_terminal_exons` is enabled (default: `true` whenever long-read alignments are supplied).
- Exact intron-chain full-length (FL) read-end extraction (`bin/extract_fl_read_ends.py`) and LAPA-like 5-bp Gaussian-smoothed mode peak trimming (`bin/trim_gtf_terminal_exons.py`) with conservative outer tie-breaking, mono-exon inverted-peak pass-through, and informational poly(A)/PAS reporting (`transcriptome/trimmed/*.trim_terminal_exons.tsv`).
- CLI parameters `--trim_terminal_exons` (default: `true`), `--trim_min_fl_reads` (default: `3`), `--trim_min_exon_len` (default: `25`), `--trim_window` (default: `5`), and `--trim_std` (default: `1.0`).
- Support for optional `long_read` `bam`/`cram` rows in `--orfs_only` samplesheets so pre-computed GTFs can be trimmed against alignments before SQANTI3 and ORF prediction.
- Unit test suite in `tests/python/test_trim_terminal_exons.py`.

## [1.4.0] - 2026-11-30

### Added

- CLI parameter `--stringtie_nascent` (default: `true`) to enable StringTie 3 nascent-aware assembly mode (`-N`) for long-read assembly; pass `--stringtie_nascent false` to disable.
- Tracked nf-core module patch `modules/nf-core/stringtie/stringtie/stringtie-stringtie.diff` gating `-b` (ballgown output) behind `task.ext.skip_ballgown`.

### Changed

- Updated `nf-core/stringtie/stringtie` and `nf-core/stringtie/merge` modules to StringTie 3.0.3 (with 3-input `[meta, srbam, lrbam]`, `mode`, `annotation_gtf` interface and `topic: versions`).
- `BAM_ASSEMBLY_STRINGTIE_LR:STRINGTIE_STRINGTIE` now runs StringTie 3.0.3 with `-L -N` (when `--stringtie_nascent` is true) and `ext.skip_ballgown = true`, avoiding the StringTie 3.0.3 segfault (exit 139) when `-N` is combined with `-b`.
- Switched union/cohort GTF merging in `GTF_MERGE_SQANTI` (and `GTF_MERGE_ORFS_ONLY`) from `LRAA_MERGE` to `STRINGTIE_MERGE` with expression/coverage/intron-retention cut-offs disabled (`-c 0 -F 0 -T 0 -f 0 -i`), publishing to `transcriptome/raw/stringtie_merge`.
- Changed default `--long_read_assembler` from `'bambu'` to `'stringtie'` (StringTie 3.0.3).
- Changed default `--sqanti3_filter_type` from `'ml'` to `'rules'` (rules-based SQANTI3 filtering).
- Updated `--include_single_exons` schema description to clarify that when `false`, assembled mono-exonic transcripts are filtered out by SQANTI3 while matching reference single-exon transcripts may be retained via rescue.

### Fixed

- Fixed `SQANTI3_FILTER` output glob in `modules/local/sqanti3/filter/main.nf` (`*_{ML,RulesFilter}_classification.txt`) so rules-based filtering no longer fails looking for `*_rules_classification.txt` (SQANTI3 6.0.1 writes `*_RulesFilter_classification.txt`).

## [1.3.3] - 2026-09-10

### Added

- nf-test `union_single_assembler.nf.test` asserting the union reannotation pass runs for multiple assemblers and not for one. Keyed on the published `*.union.reannotated.gtf` marker rather than `workflow.success`, which the bug below satisfied

### Fixed

- `reannotate_gtf` now assigns one `NovelGene<N>` per novel **locus** instead of one per novel **transcript**. The rename loop iterates over `groupby("transcript_id")` (Go: `groupOrder`) and minted the novel gene ID from the same counter used for the transcript ID, so a distinct gene was created for every transcript and no two isoforms of a novel locus could ever share a `gene_id` — by construction, not as an artifact of the data. The assembler's own locus (`gene_id` on the input, passed through by `gffcompare`, e.g. `g:chr16:+:comp-189`) was read into `old_gene_id` and written to the id-mapping TSV, but never used to assign the new ID. Novel gene IDs are now keyed on that input locus. On the union transcriptome of a 99-sample cohort this had split 453,361 novel transcripts across 234,859 real loci into 453,361 single-transcript pseudo-genes, inflating the novel gene count ~1.9x (worst locus: 436 isoforms reported as 436 genes) and making any gene-level analysis of novel loci — including differential transcript _usage_, which is undefined for a single-isoform gene — impossible. Transcript IDs and reference (`ENSG`/`ENST`) assignments are unchanged. Fixed identically in `bin/reannotate_gtf.go` (what the container builds and the pipeline runs) and `bin/reannotate_gtf.py`
- The union assembly path is now skipped when only one assembler is selected. `GTF_MERGE_SQANTI` ran `GFFCOMPARE` and `REANNOTATEGTF` on every GTF, including the single-assembler passthrough that `LRAA_MERGE` correctly skipped. That pass re-annotated an already-annotated GTF, and `gffcompare` only emits `ref_gene_id` when the assembler's `gene_id` disagrees with the reference gene it matched — so once a GTF carried reference `ENSG` IDs, `gffcompare` stayed silent and `reannotate_gtf` fell back to minting `NovelGene<N>`. On a bambu cohort run this replaced 37,781 of 37,815 gene IDs with placeholders, 37,378 of them on reference `ENST` transcripts, which propagated into the proteome FASTA as `GN=NovelGene<N>`. Every GTF reaching `assembly_ch` is already reference-annotated (bambu natively; LRAA and StringTie via `REANNOTATEGTF` in their own subworkflows), so the union pass is only ever correct for the `LRAA_MERGE` output. Affected any single-assembler run, not just bambu
- `BAMBU_FILTER` now passes `--merge=TRUE` in multisample mode. The flag was gated on `meta.id == "merge"`, but `BAM_ASSEMBLY_BAMBU` relabels the merged summarized experiment to `cohort` before `SEMERGE` (so `groupTuple` collapses all samples), so the flag was never set. `bambu_filter.R` then took the single-sample subsetting branch, which is a 2-D logical subscript once `fullLengthCounts` has more than one column, and aborted with `Error: array-like subscript has more than one effective dimension` on any cohort of more than one sample

## [1.3.2] - 2026-07-29

### Added

- SQANTI3 QC/Filter/Rescue transcriptome curation via new `GTF_MERGE_SQANTI` subworkflow (replaces `GTF_MERGE_ANNOTATE`), classifying isoforms against the reference, removing ML- or rules-flagged artifacts, and rescuing discarded transcripts that match reference annotations
- CLI parameter `--skip_sqanti3` to skip SQANTI3 curation and use the reannotated GTF directly (default: false)
- CLI parameter `--sqanti3_filter_type` to select SQANTI3 filter strategy: `'ml'` (machine learning, default) or `'rules'`
- CLI parameter `--skip_union_assembly` to skip the LRAA_MERGE union step across assemblers
- CLI parameter `--skip_orfs` to stop after transcript assembly and produce only the assembled GTF, skipping ORF prediction
- Final SQANTI3 QC pass on the rescued transcriptome for reporting
- `docker/sqanti3/Dockerfile` custom image (adds `RColorConesa` and fixes timezone for the SQANTI3 filter report)
- nf-metro pipeline diagram (`docs/metromap.svg`) embedded in the README introduction

### Changed

- Renamed `GTF_MERGE_ANNOTATE` subworkflow to `GTF_MERGE_SQANTI`; merge/reannotate steps now feed into SQANTI3 curation
- LRAA_MERGE now filters out unstranded transcripts before merging, since LRAA merge cannot handle them
- Rewrote `reannotate_gtf.py` in Go (`reannotate_gtf.go`) for ~2700x speedup on large cohort GTFs. Validated against Python version on a 1000-transcript subset (identical logic: same exact-match ENST/ENSG assignments, same novel gene counts, same class_code distributions). Tested on full 821K-transcript SarcAtlas cohort GTF (921MB) in 12s vs estimated ~9h in Python.
- Bumped `reannotate_gtf` to 1.0.1

### Removed

- `GTF_MERGE_ANNOTATE` subworkflow and its LRAA/SQANTI wrapper modules, superseded by `GTF_MERGE_SQANTI`

### Fixed

- StringTie merge and gene prediction (`gtfToGenePred`) fixes for SQANTI3 compatibility
- Race condition in SQANTI3 QC when running across multiple samples
- Single-sample vs multi-sample handling in the SQANTI3 curation path
- R timezone error in the SQANTI3 filter report

## [1.3.1] - 2026-05-16

### Added

- CLI parameter `--orfs_only` to skip assembly and use pre-computed GTFs from the samplesheet for ORF prediction only
- Generic `gtf` filetype in samplesheet (replaces `lraa_gtf`)
- nf-test for ORFs-only workflow (`orfs_only.nf.test`)
- Multi-assembler support: `--long_read_assembler` now accepts comma-separated values (e.g. `bambu,lraa,stringtie`) to run multiple assemblers and merge results
- GTF merge and annotate subworkflow (`GTF_MERGE_ANNOTATE`) for merging assemblies across multiple assemblers
- BAM QC subworkflow (`BAM_QC`) with Samtools Stats, NanoPlot, RSeQC bamstat, and Picard CollectRnaSeqMetrics
- CLI parameter `--qc_only` to run only read filtering and QC (skips assembly and ORF prediction)
- CLI parameter `--skip_qc` to skip the QC subworkflow entirely
- CRAM input support: samplesheet now accepts `cram` filetype entries (automatically converted to BAM)
- CRAM output for filtered reads to reduce storage footprint via samtools/convert
- QC outputs integrated into MultiQC report
- nf-test for QC-only workflow (`qc_only.nf.test`)

### Removed

- CLI parameter `--skip_lraa_discovery` (superseded by `--orfs_only`)
- `lraa_gtf` filetype from samplesheet (replaced by `gtf`)

### Changed

- `--long_read_assembler` parameter changed from enum to pattern-validated string to support comma-separated multi-assembler selection
- Merge step only runs when needed (skipped for single-assembler, single-sample runs)
- Merge ID switched from sample-level to cohort-level for multi-assembler merging
- Separate publishDir paths for short-read and long-read StringTie outputs
- Simplified CI workflow configuration

### Fixed

- StringTie merge across multiple assemblers
- Merging multiple assemblers in single-sample vs multi-sample mode
- Unstranded transcripts now dropped during reannotation
- Bambu bug fix when running alongside other assemblers
- Misleading output file naming in multi-assembler mode
- Reannotated GTF naming consistency
- Schema validation to allow multiple long-read assemblers
- Bambu filter now outputs a `detected` flag for downstream filtering

## [1.3.0] - 2026-05-05

### Added

- LRAA (Long Read Assembly and Annotation) as an alternative long-read assembler via `--long_read_assembler lraa`
- StringTie long-read mode as an alternative long-read assembler via `--long_read_assembler stringtie`
- CLI parameter `--long_read_assembler` to select the long-read transcript assembler (options: `bambu`, `lraa`, `stringtie`)
- CLI parameter `--skip_lraa_discovery` to skip LRAA assembly and use pre-computed GTFs from the samplesheet (proceeds directly to merge/reannotate/quantify)
- Strand-specific ORF prediction with Transdecoder as the default
- FAI index support for reference genome

### Changed

- CI profile ordering (`docker,test` → ensures test resource limits take precedence on GitHub runners)
- Updated LRAA to version 0.16.1

### Fixed

- Resource limits not being applied on GitHub runners due to profile ordering
- Output naming for non-NDR assemblers
- Glob patterns on LRAA modules
- Duplicate transcript structures and pruning of transcripts exceeding chromosome boundaries
- Novel transcript annotation in reannotate GTF
- Don't re-run quantification on reannotated LRAA GTF
- Don't run Bambu in preprocessing if not selected as the assembler

## [1.2.2] - 2026-04-16

### Added

- CLI parameter `--min_orf_len` to modulate minimum ORF length for Transdecoder (default: 100)

### Fixed

- Fixed SEQKIT_RMDUP publish renaming bug for multiple fasta outputs; uses `ext.prefix` to set output filename instead of `saveAs` rename
- Fixed publish results when only long-read data is supplied (no short-reads)
- Fixed merging long- and short-read data in single sample mode
- Fixed publishDir evaluation in SEMERGE at runtime
- Propagate NDR in file naming for correct output directory structure
- Give short/long-read merged proteomes subject ID prefix for proper sample identification

## [1.2.1] - 2026-03-04

### Fixed

- Fixed `meta.tool` not being set for bambu assemblies when `--short_reads` is disabled, which prevented TRANSDECODER2FASTA from publishing output correctly

## [1.2.0] - 2026-02-10

### Added

- Short-read RNA-seq support via StringTie integration
  - New `--short_reads` flag to enable short-read transcript assembly and quantification
  - StringTie-based assembly runs in parallel with Bambu for long-read data
  - Short-read and long-read ORF predictions are merged into unified proteome database
- Local seqkit_rmdup module with additional outputs for duplicate sequence tracking (`-D` and `-d` flags)
- New `--fusions` flag to control inclusion of fusion predictions in final proteome database
- Stub test implementations for all local modules (BAMBU_ASSEMBLY, BAMBU_FILTER, BAMBU_READCLASSES, SEMERGE, TRANSDECODER2FASTA, FUSIONFASTA, MERGEFUSIONS)
- Conditional fusion processing logic that handles samples without fusion data

### Changed

- **BREAKING**: Samplesheet format updated to support multiple samples per subject/patient
  - Added required `subject_id` column for patient/subject identifier
  - Renamed `sample` column to `sample_id`
  - `subject_id` is available in metadata as `meta.subject_id` for future subject-level processing
- FASTA_MERGE_ANNOTATE subworkflow now handles both bambu and stringtie outputs
  - Branching logic to separate outputs by tool type
  - CAT_CAT_SAMPLES process to merge bambu and stringtie fastas per sample
  - Updated publishDir configuration for proper routing of outputs to NDR directories
- FASTA_MERGE_ANNOTATE subworkflow now accepts `run_fusions` parameter to conditionally process fusion data
- Fusion processing is now opt-in via `--fusions` flag rather than automatic when fusion files are present
- Improved workflow logic to prevent empty channel errors when fusion data is not provided
- Moved seqkit/rmdup to local modules to support custom duplicate tracking outputs
- README updated with detailed `--fusions` flag usage examples and requirements

### Fixed

- Empty channel error in FASTA_MERGE_ANNOTATE when fusion files are not provided
- Pipeline now correctly handles mixed datasets where some samples have fusions and others don't
- Proper publishing of stringtie outputs to appropriate NDR directories (using params.NDR fallback)

### Removed

- Deprecated WRITEFASTA module (replaced by TRANSDECODER2FASTA)

## [1.1.1] - 2025-11-14

### Changed

- `ci.yml` updated with disk cleanup

### Fixed

- Fixed bug in transdecoder modules preventing correct processing of multiple samples simultaneously (moved transdecoder/longorf to local module and corrected input tuple structure in transdecoder/predict to properly pass folder parameter)

## [1.1.0] - 2025-11-12

### Added

- Support for ctat-lr-fusion input format (replacing JAFFAL for fusion analysis)
- New module: MERGEFUSIONS for processing and merging fusion contigs
- New module: FUSIONFASTA for extracting fusion sequences
- SwissProt concatenation functionality for multi-sample proteome databases
- SEQKIT modules (rmdup and stats) for sequence deduplication and statistics
- `--skip_multisample` flag to skip multi-sample transcript merging
- Support for starting from cached Bambu read class files via `rcFile` column in samplesheet
- BLAST integration into Transdecoder workflow for improved ORF prediction
- CLAUDE.md documentation for AI-assisted development guidance

### Changed

- Fusion workflow migrated from JAFFAL to ctat-lr-fusion format
- Enhanced transdecoder2fasta module with improved FASTA formatting
- Improved FASTA merge and annotation workflow
- Updated test configurations and snapshots

### Fixed

- Various fixes for predict_orfs subworkflow
- Improved samtools index handling
- Parameter and schema validation fixes
- PublishDir path corrections

## [1.0.0] - 2025-11-01

First stable release of kentsislab/proteomegenerator3.

### Changed

- Updated README.md with version 1.0.0 and biorxiv citation.

## [1.0.0dev] - 2025-07-23

Initial release of kentsislab/proteomegenerator3, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- Transcript assembly & quant with bambu
- Flags to pre-filter reads before assembly on read length & mapq (useful for samples with inadequate QC)
- Flags to pre-filter reads on accessory chromosomes (can sometimes cause issues for Bambu)
- Flag to adjust NDR in bambu
- ORF prediction for transcripts & fusions using TransDecoder
- reformatting of fasta for use with MSFragger, DIA-NN, and Spectronaut
- nf-test and test datasets
- updated README.md
