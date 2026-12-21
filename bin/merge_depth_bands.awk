#!/usr/bin/awk -f
# mosdepth's windows (chrom, start, end, mean depth) -> the coverage track's bedGraph, adjacent windows merged
# while their depths stay in one depth band. Run with -v bands=<lower edges>, e.g. bands=0,1,5,10. Only GRCh38's
# primary chromosomes are kept

BEGIN {
    FS = OFS = "\t"
    n_edges = split(bands, edges, ",")
    for (i = 1; i <= 22; i++) {
        primary["chr" i]
    }
    primary["chrX"]
    primary["chrY"]
    primary["chrM"]
}

# the index of the band a depth falls in: [edges[i], edges[i + 1]), the top band unbounded
function band_of(depth,    i) {
    for (i = n_edges; i > 1; i--) {
        if (depth + 0 >= edges[i] + 0) {
            return i
        }
    }
    return 1
}

function flush() {
    if (open) {
        printf "%s\t%d\t%d\t%.2f\n", chrom, start, end, weighted / (end - start)
    }
    open = 0
}

!($1 in primary) { next }

{
    band = band_of($4)
    if (open && ($1 != chrom || band != current)) {
        flush()
    }
    if (!open) {
        chrom = $1
        start = $2
        current = band
        weighted = 0
        open = 1
    }
    end = $3
    weighted += ($3 - $2) * $4
}

END { flush() }
