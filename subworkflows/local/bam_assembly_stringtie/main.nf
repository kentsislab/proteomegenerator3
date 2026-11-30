// transcript assembly and quant with stringtie (long-read and short-read)
include { STRINGTIE_STRINGTIE } from '../../../modules/nf-core/stringtie/stringtie/main'
include { STRINGTIE_MERGE     } from '../../../modules/nf-core/stringtie/merge/main'
include { GFFCOMPARE          } from '../../../modules/nf-core/gffcompare/main'
include { REANNOTATEGTF       } from '../../../modules/local/reannotategtf/main'
workflow BAM_ASSEMBLY_STRINGTIE {
    take:
    ch_bam // channel: [ val(meta), [ bam ] ]
    ref_gtf
    skip_multisample // val
    sample_count // val
    ref_fai // val: path(genome fai)
    mode // val: StringTie mode list, e.g. ['long-reads-assembly'] or []

    main:
    ch_versions = channel.empty()
    stringtie_out_ch = channel.empty()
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
        stringtie_out_ch = stringtie_out_ch.mix(STRINGTIE_STRINGTIE.out.transcript_gtf)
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
        stringtie_out_ch = stringtie_out_ch.mix(
            STRINGTIE_MERGE.out.merged_gtf
        )
    }
    // run gffcompare to determine which transcripts are non-canonical
    GFFCOMPARE(
        stringtie_out_ch,
        [[], [], []],
        [[id: "ref"], ref_gtf],
    )
    ch_versions = ch_versions.mix(GFFCOMPARE.out.versions)
    // reannotate gffcompare output with reference IDs
    REANNOTATEGTF(GFFCOMPARE.out.annotated_gtf, ref_fai)
    ch_versions = ch_versions.mix(REANNOTATEGTF.out.versions)

    emit:
    versions = ch_versions
    gtf      = REANNOTATEGTF.out.gtf
}
