// transcript assembly and quant with stringtie (long-read and short-read)
include { STRINGTIE_STRINGTIE     } from '../../../modules/nf-core/stringtie/stringtie/main'
include { STRINGTIE_MERGE         } from '../../../modules/nf-core/stringtie/merge/main'
include { GFFCOMPARE              } from '../../../modules/nf-core/gffcompare/main'
include { REANNOTATEGTF           } from '../../../modules/local/reannotategtf/main'
include { EXTRACT_FL_READ_ENDS    } from '../../../modules/local/trimterminalexons/extract/main'
include { TRIM_GTF_TERMINAL_EXONS } from '../../../modules/local/trimterminalexons/trim/main'

workflow BAM_ASSEMBLY_STRINGTIE {
    take:
    ch_bam // channel: [ val(meta), [ bam ] ]
    ref_gtf
    skip_multisample // val
    sample_count // val
    ref_fai // channel: path(genome fai)
    ref_fasta // val: path(genome fasta)
    mode // val: StringTie mode list, e.g. ['long-reads-assembly'] or []
    trim_terminal_exons // val: boolean — enable LAPA-like terminal-exon trimming for LR assemblies

    main:
    ch_versions = channel.empty()
    ch_trim_report = channel.empty()
    stringtie_out_ch = channel.empty()
    ch_ref_fai = ref_fai.first()
    is_long_read = (mode instanceof List) ? mode.contains('long-reads-assembly') : (mode?.toString()?.contains('long-reads-assembly') ?: false)
    stringtie_bam_ch = ch_bam.map { meta, bam ->
        is_long_read ? [meta, [], bam] : [meta, bam, []]
    }
    STRINGTIE_STRINGTIE(
        stringtie_bam_ch,
        mode,
        ref_gtf,
    )
    if (skip_multisample || sample_count == 1) {
        if (trim_terminal_exons && is_long_read) {
            // Single-sample mode: trim outer terminal exons right after STRINGTIE_STRINGTIE
            ch_extract_in = ch_bam
                .map { meta, bam -> [meta.id, meta, bam] }
                .join(STRINGTIE_STRINGTIE.out.transcript_gtf.map { meta, gtf -> [meta.id, gtf] }, by: 0)
                .map { _id, meta, bam, gtf -> [meta, bam, gtf] }
            EXTRACT_FL_READ_ENDS(ch_extract_in, ref_fasta, ch_ref_fai)
            ch_versions = ch_versions.mix(EXTRACT_FL_READ_ENDS.out.versions.first())

            ch_trim_in = STRINGTIE_STRINGTIE.out.transcript_gtf
                .map { meta, gtf -> [meta.id, meta, gtf] }
                .join(EXTRACT_FL_READ_ENDS.out.fl_ends.map { meta, fl -> [meta.id, [fl]] }, by: 0)
                .map { _id, meta, gtf, fl_list -> [meta, gtf, fl_list] }
            TRIM_GTF_TERMINAL_EXONS(ch_trim_in, ref_fasta, ch_ref_fai)
            ch_versions = ch_versions.mix(TRIM_GTF_TERMINAL_EXONS.out.versions.first())
            ch_trim_report = ch_trim_report.mix(TRIM_GTF_TERMINAL_EXONS.out.report)
            stringtie_out_ch = stringtie_out_ch.mix(TRIM_GTF_TERMINAL_EXONS.out.gtf)
        }
        else {
            stringtie_out_ch = stringtie_out_ch.mix(STRINGTIE_STRINGTIE.out.transcript_gtf)
        }
    }
    else {

        merge_ch = STRINGTIE_STRINGTIE.out.transcript_gtf
            .map { _meta, gtf -> gtf }
            .collect()
            .map { gtfs -> [[id: "cohort", subject_id: "cohort"], gtfs] }
        // merge assembled transcripts across samples
        STRINGTIE_MERGE(
            merge_ch,
            [[], []],
        )
        if (trim_terminal_exons && is_long_read) {
            // Multi-sample mode: scatter FL read-end extraction over sample alignments, reduce in TRIM_GTF_TERMINAL_EXONS
            ch_extract_in = ch_bam
                .combine(STRINGTIE_MERGE.out.merged_gtf.map { _meta, gtf -> gtf })
            EXTRACT_FL_READ_ENDS(ch_extract_in, ref_fasta, ch_ref_fai)
            ch_versions = ch_versions.mix(EXTRACT_FL_READ_ENDS.out.versions.first())

            ch_grouped_fl = EXTRACT_FL_READ_ENDS.out.fl_ends
                .map { _meta, fl -> ["cohort", fl] }
                .groupTuple()
            ch_trim_in = STRINGTIE_MERGE.out.merged_gtf
                .map { meta, gtf -> ["cohort", meta, gtf] }
                .join(ch_grouped_fl, by: 0)
                .map { _key, meta, gtf, fl_list -> [meta, gtf, fl_list] }
            TRIM_GTF_TERMINAL_EXONS(ch_trim_in, ref_fasta, ch_ref_fai)
            ch_versions = ch_versions.mix(TRIM_GTF_TERMINAL_EXONS.out.versions.first())
            ch_trim_report = ch_trim_report.mix(TRIM_GTF_TERMINAL_EXONS.out.report)
            stringtie_out_ch = stringtie_out_ch.mix(TRIM_GTF_TERMINAL_EXONS.out.gtf)
        }
        else {
            stringtie_out_ch = stringtie_out_ch.mix(
                STRINGTIE_MERGE.out.merged_gtf
            )
        }
    }
    // run gffcompare to determine which transcripts are non-canonical
    GFFCOMPARE(
        stringtie_out_ch,
        [[], [], []],
        [[id: "ref"], ref_gtf],
    )
    ch_versions = ch_versions.mix(GFFCOMPARE.out.versions)
    // reannotate gffcompare output with reference IDs
    REANNOTATEGTF(GFFCOMPARE.out.annotated_gtf, ch_ref_fai)
    ch_versions = ch_versions.mix(REANNOTATEGTF.out.versions)

    emit:
    versions    = ch_versions
    gtf         = REANNOTATEGTF.out.gtf
    trim_report = ch_trim_report
}
