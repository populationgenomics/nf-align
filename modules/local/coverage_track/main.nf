/*
 * The coverage track: mosdepth's 100 bp windows as a bigWig for viewing in IGV. Adjacent windows whose mean depths
 * fall in the same depth band merge into one segment, shown at their length-weighted mean depth, and only GRCh38's
 * primary chromosomes are kept (bin/merge_depth_bands.awk). It's an interpretation of mosdepth's windows, for
 * viewing, not a replacement for them.
 *
 * Reads only mosdepth's windows and the .fai of the CRAM's own reference, never the CRAM. A bigWig holds its own
 * index and zoom levels, so there's no index file.
 */
process COVERAGE_TRACK {
    tag "${meta.id}"

    input:
    // the .fai of the CRAM's own reference, for the chromosome sizes, staged apart so it can't collide with mosdepth's files
    tuple val(meta), path(regions), path(fai, stageAs: 'ref/*')
    val bands // the depth bands' lower edges, comma-separated, from 0 up

    output:
    tuple val(meta), path("${meta.id}.coverage.bw")

    script:
    // mosdepth writes the windows in reference order, but bedGraphToBigWig needs case-sensitive name order.
    // The chromosome sizes are the .fai's, for only the chromosomes the track keeps
    """
    zcat ${regions} \\
        | awk -v bands=${bands} -f "\$(command -v merge_depth_bands.awk)" \\
        | LC_ALL=C sort -k1,1 -k2,2n > ${meta.id}.coverage.bedGraph
    awk 'NR == FNR { kept[\$1]; next } \$1 in kept { print \$1 "\\t" \$2 }' ${meta.id}.coverage.bedGraph ${fai} > chrom.sizes
    bedGraphToBigWig ${meta.id}.coverage.bedGraph chrom.sizes ${meta.id}.coverage.bw
    """

    // echoes the bands, for the stub tests to check
    stub:
    """
    echo "bands=${bands}"
    touch ${meta.id}.coverage.bw
    """
}
