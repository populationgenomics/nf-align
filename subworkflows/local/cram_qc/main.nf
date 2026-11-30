/*
 * CRAM QC: VerifyBamID, samtools stats, Picard metrics and mosdepth coverage of each CRAM, in parallel, one task per
 * tool's image, then a coverage track made from mosdepth's windows. The CRAMs are newly aligned ones, and with
 * --qc_aligned already-aligned ones too, so each comes with the reference it was written against. An SG is emitted
 * only once all five tasks have succeeded, so its CRAM QC is all or nothing.
 */

include { VERIFYBAMID } from '../../../modules/local/verifybamid'
include { SAMTOOLS_STATS } from '../../../modules/local/samtools_stats'
include { PICARD_METRICS } from '../../../modules/local/picard_metrics'
include { MOSDEPTH } from '../../../modules/local/mosdepth'
include { COVERAGE_TRACK } from '../../../modules/local/coverage_track'

workflow CRAM_QC {
    take:
    crams           // [meta, cram, crai, fasta, fai, dict], each CRAM with the reference it was written against
    contamination   // value: [ud, bed, mu], VerifyBamID's resources for the sequencing type
    intervals       // value: genome coverage, or exome evaluation, BED format
    sequencing_type // string: genome | exome
    bands           // string: the coverage track's depth bands' lower edges, comma-separated, from 0 up

    main:
    def verify = VERIFYBAMID(crams, contamination, sequencing_type)
    def stats = SAMTOOLS_STATS(crams)
    def picard = PICARD_METRICS(crams, intervals, sequencing_type)
    def coverage = MOSDEPTH(crams)

    // the track reads only mosdepth's windows, and the .fai of the CRAM's own reference for the chromosome sizes
    def track = COVERAGE_TRACK(
        coverage.regions.map { meta, regions -> [meta.id, meta, regions] }
            .join(crams.map { meta, _cram, _crai, _fasta, fai, _dict -> [meta.id, fai] })
            .map { _id, meta, regions, fai -> [meta, regions, fai] },
        bands,
    )

    // keyed by SG ID; join drops an SG missing from any of the five
    def complete = verify.map { meta, selfsm -> [meta.id, meta, [selfsm]] }
        .join(stats.map { meta, samtools -> [meta.id, [samtools]] })
        .join(picard.map { meta, f1, f2, f3, f4, f5, f6 -> [meta.id, [f1, f2, f3, f4, f5, f6]] })
        .join(coverage.metrics.map { meta, global, region, summary, quantized -> [meta.id, [global, region, summary, quantized]] })
        .join(coverage.regions.map { meta, regions -> [meta.id, [regions]] })
        .join(track.map { meta, bigwig -> [meta.id, [bigwig]] })
        .map { _id, meta, selfsm, samtools, metrics, depth, windows, bigwig -> [meta, selfsm + samtools + metrics + depth + windows + bigwig] }

    emit:
    qc = complete // [meta, [the SG's QC files]], for SGs whose every QC task succeeded
}
