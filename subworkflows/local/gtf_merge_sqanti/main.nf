// Merge per-tool assembler GTFs into a single union assembly,
// reannotate with reference IDs, track provenance, and curate with SQANTI3.
//
// Supports both multi-assembler (STRINGTIE_MERGE → annotate → SQANTI3) and
// single-assembler (skip merge, annotate → SQANTI3) modes.

include { STRINGTIE_MERGE                     } from '../../../modules/nf-core/stringtie/merge/main'
include { GFFCOMPARE ; GFFCOMPARE as GFFCOMPARE_PROVENANCE } from '../../../modules/nf-core/gffcompare/main'
include { REANNOTATEGTF                       } from '../../../modules/local/reannotategtf/main'
include { EXTRACT_FL_READ_ENDS                } from '../../../modules/local/trimterminalexons/extract/main'
include { TRIM_GTF_TERMINAL_EXONS             } from '../../../modules/local/trimterminalexons/trim/main'
include { SQANTI3_QC                          } from '../../../modules/local/sqanti3/qc/main'
include { SQANTI3_QC as SQANTI3_QC_FINAL      } from '../../../modules/local/sqanti3/qc/main'
include { SQANTI3_FILTER                      } from '../../../modules/local/sqanti3/filter/main'
include { SQANTI3_RESCUE                      } from '../../../modules/local/sqanti3/rescue/main'

workflow GTF_MERGE_SQANTI {
    take:
    assembly_ch // channel: [ val(meta), path(gtf) ] — per-tool GTFs with meta.tool set
    ref_gtf // val: path to reference GTF
    ref_fai // channel: path to reference FASTA index
    ref_fasta // val: path to reference genome FASTA
    skip_sqanti3 // val: boolean — skip SQANTI3 QC/filter/rescue
    skip_union_assembly // val: boolean — skip STRINGTIE_MERGE across assemblers
    ch_alignments // channel: [ val(meta), path(bam_or_cram) ] — optional alignments for terminal-exon trimming
    trim_terminal_exons // val: boolean — run CRAM/BAM-native terminal-exon trimming before SQANTI3

    main:
    ch_versions = channel.empty()
    ch_trim_report = channel.empty()
    ch_ref_fai = ref_fai

    //
    // Step 1: Conditional merge (only when multiple assemblers and not skipped)
    //
    if (!skip_union_assembly) {
        // Group GTFs by subject_id to detect multi-assembler vs single-assembler
        grouped_gtfs = assembly_ch
            .map { meta, gtf ->
                [[id: meta.subject_id], gtf]
            }
            .groupTuple()

        // Split into groups that need merging (>1 GTF) and those that don't (1 GTF)
        grouped_gtfs
            .branch {
                merge: it[1].size() > 1
                single: true
            }
            .set { branch_gtfs }

        // Merge multi-assembler GTFs with StringTie --merge
        STRINGTIE_MERGE(branch_gtfs.merge, [[], []])

        // Combine: merged GTFs + single-assembler GTFs (passed through)
        merged_or_single_gtf = STRINGTIE_MERGE.out.merged_gtf.mix(branch_gtfs.single.map { meta, gtfs -> [meta, gtfs[0]] })

        //
        // Annotate merged GTF against reference
        //
        GFFCOMPARE(
            merged_or_single_gtf,
            [[], [], []],
            [[id: "ref"], ref_gtf],
        )
        ch_versions = ch_versions.mix(GFFCOMPARE.out.versions)

        // Reannotate with reference IDs (ENST/ENSG for canonical, novel prefixes for new)
        REANNOTATEGTF(GFFCOMPARE.out.annotated_gtf, ch_ref_fai)
        ch_versions = ch_versions.mix(REANNOTATEGTF.out.versions)

        // Provenance tracking (which tool(s) contributed each transcript)
        GFFCOMPARE_PROVENANCE(
            assembly_ch.map { _meta, gtf -> gtf }.collect().map { gtfs -> [[id: "provenance"], gtfs] },
            [[], [], []],
            REANNOTATEGTF.out.gtf,
        )
        ch_versions = ch_versions.mix(GFFCOMPARE_PROVENANCE.out.versions)

        annotated_gtf = REANNOTATEGTF.out.gtf.map { meta, gtf -> [meta + [trim_key: meta.id], gtf] }
        ch_mapping = REANNOTATEGTF.out.mapping
        ch_tracking = GFFCOMPARE_PROVENANCE.out.tracking
    }
    else {
        // Skip union assembly: GTFs are already annotated by their respective assembler workflows
        // Preserve sample-level trim_key (meta.id) so multiple samples sharing a subject_id
        // match 1-to-1 with their own alignments instead of forming a Cartesian product.
        annotated_gtf = assembly_ch.map { meta, gtf -> [[id: meta.subject_id, trim_key: meta.id ?: meta.subject_id], gtf] }
        ch_mapping = channel.empty()
        ch_tracking = channel.empty()
    }

    //
    // Step 2: Optional CRAM/BAM-native terminal-exon trimming before SQANTI3
    // Uses remainder: true so any GTF without matching alignments passes through
    // unchanged rather than being silently dropped.
    //
    if (trim_terminal_exons) {
        ch_extract_in = ch_alignments
            .map { aln_meta, aln -> [aln_meta.group_id ?: aln_meta.id ?: aln_meta.subject_id, aln_meta, aln] }
            .combine(annotated_gtf.map { gtf_meta, gtf -> [gtf_meta.trim_key, gtf] }, by: 0)
            .map { group_id, aln_meta, aln, gtf -> [aln_meta + [group_id: group_id], aln, gtf] }
        EXTRACT_FL_READ_ENDS(ch_extract_in, ref_fasta, ch_ref_fai)
        ch_versions = ch_versions.mix(EXTRACT_FL_READ_ENDS.out.versions.first())

        ch_grouped_fl = EXTRACT_FL_READ_ENDS.out.fl_ends
            .map { aln_meta, fl -> [aln_meta.group_id, fl] }
            .groupTuple()
        annotated_gtf
            .map { gtf_meta, gtf -> [gtf_meta.trim_key, [id: gtf_meta.id], gtf] }
            .join(ch_grouped_fl, by: 0, remainder: true)
            .branch { _group_id, gtf_meta, gtf, fl_list ->
                to_trim: fl_list != null
                    return [gtf_meta, gtf, fl_list]
                passthrough: true
                    return [gtf_meta, gtf]
            }
            .set { ch_trim_branch }
        TRIM_GTF_TERMINAL_EXONS(ch_trim_branch.to_trim, ref_fasta, ch_ref_fai)
        ch_versions = ch_versions.mix(TRIM_GTF_TERMINAL_EXONS.out.versions.first())
        ch_trim_report = TRIM_GTF_TERMINAL_EXONS.out.report
        pre_sqanti_gtf = TRIM_GTF_TERMINAL_EXONS.out.gtf.mix(ch_trim_branch.passthrough)
    }
    else {
        pre_sqanti_gtf = annotated_gtf.map { gtf_meta, gtf -> [[id: gtf_meta.id], gtf] }
    }

    //
    // Step 3: SQANTI3 QC → Filter → Rescue (unless skipped)
    //
    if (!skip_sqanti3) {
        // QC: classify isoforms against reference (skipORF, force_id_ignore)
        SQANTI3_QC(pre_sqanti_gtf, ref_gtf, ref_fasta, ch_ref_fai)
        ch_versions = ch_versions.mix(SQANTI3_QC.out.versions)

        // Filter: ML-based artifact removal
        sqanti3_filter_input = SQANTI3_QC.out.classification.join(SQANTI3_QC.out.corrected_gtf, by: 0)
        SQANTI3_FILTER(sqanti3_filter_input)
        ch_versions = ch_versions.mix(SQANTI3_FILTER.out.versions)

        // Rescue: recover reference transcripts for discarded artifacts
        sqanti3_rescue_input = SQANTI3_FILTER.out.classification
            .join(SQANTI3_FILTER.out.filtered_gtf, by: 0)
            .join(SQANTI3_QC.out.corrected_fasta, by: 0)
            .join(SQANTI3_FILTER.out.random_forest, by: 0, remainder: true)
            .map { meta, classif, gtf, fasta, rf -> [meta, classif, gtf, fasta, rf ?: []] }
        SQANTI3_RESCUE(sqanti3_rescue_input, ref_gtf, ref_fasta)
        ch_versions = ch_versions.mix(SQANTI3_RESCUE.out.versions)

        // Final curated GTF comes from rescue
        curated_gtf = SQANTI3_RESCUE.out.rescued_gtf.map { meta, gtf -> [meta + [tool: 'union'], gtf] }
        sqanti_classification = SQANTI3_RESCUE.out.classification

        // Final QC: classify the rescued transcriptome for reporting
        SQANTI3_QC_FINAL(SQANTI3_RESCUE.out.rescued_gtf, ref_gtf, ref_fasta, ch_ref_fai)
        ch_versions = ch_versions.mix(SQANTI3_QC_FINAL.out.versions)
    }
    else {
        // Skip SQANTI3: use annotated/trimmed GTF directly
        curated_gtf = pre_sqanti_gtf.map { meta, gtf -> [meta + [tool: 'union'], gtf] }
        sqanti_classification = channel.empty()
    }

    emit:
    gtf            = curated_gtf // channel: [ val(meta), path(gtf) ] — curated GTF (SQANTI3 rescued or annotated)
    mapping        = ch_mapping // channel: [ val(meta), path(tsv) ] — ID mapping table (empty when skip_union_assembly)
    tracking       = ch_tracking // channel: [ val(meta), path(tracking) ] — provenance (empty when skip_union_assembly)
    classification = sqanti_classification // channel: [ val(meta), path(txt) ] — SQANTI3 classification (empty if skipped)
    trim_report    = ch_trim_report // channel: [ val(meta), path(tsv) ] — terminal-exon trimming report (empty if skipped)
    versions       = ch_versions // channel: [ versions.yml ]
}
