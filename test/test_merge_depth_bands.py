"""bin/merge_depth_bands.awk: mosdepth's 100 bp windows (chrom, start, end, mean depth) -> the coverage track's
bedGraph, adjacent windows merged by depth band (DESIGN.md, COVERAGE_TRACK). Run as COVERAGE_TRACK runs it."""

import subprocess
from pathlib import Path

SCRIPT = Path(__file__).parents[1] / 'bin' / 'merge_depth_bands.awk'
BANDS = '0,1,5,10,15,25,40,60,80,100,150,200,300'


def merge(windows: list[tuple], bands: str = BANDS) -> list[tuple]:
    """Runs the merge over windows, returning the bedGraph's rows as (chrom, start, end, depth) strings."""
    text = ''.join('\t'.join(str(field) for field in window) + '\n' for window in windows)
    result = subprocess.run(
        ['awk', '-v', f'bands={bands}', '-f', str(SCRIPT)],
        input=text,
        capture_output=True,
        text=True,
        check=True,
    )
    return [tuple(line.split('\t')) for line in result.stdout.splitlines()]


def test_adjacent_windows_in_one_band_merge_into_their_length_weighted_mean():
    # 10.00 and 13.00 are both in [10,15); the last window of a chromosome is short, so weights differ
    windows = [('chr1', 0, 100, '10.00'), ('chr1', 100, 200, '12.00'), ('chr1', 200, 250, '13.00')]
    assert merge(windows) == [('chr1', '0', '250', '11.40')]


def test_a_window_in_another_band_starts_a_new_segment():
    # [25,40), then [15,25), then [25,40) again: the bands are where segments break
    windows = [('chr1', 0, 100, '30.00'), ('chr1', 100, 200, '20.00'), ('chr1', 200, 300, '39.00')]
    assert merge(windows) == [
        ('chr1', '0', '100', '30.00'),
        ('chr1', '100', '200', '20.00'),
        ('chr1', '200', '300', '39.00'),
    ]


def test_a_new_chromosome_starts_a_new_segment():
    windows = [('chr1', 0, 100, '30.00'), ('chr1', 100, 150, '31.00'), ('chr2', 0, 100, '32.00')]
    assert merge(windows) == [('chr1', '0', '150', '30.33'), ('chr2', '0', '100', '32.00')]


def test_only_the_primary_chromosomes_are_kept():
    primary = [f'chr{n}' for n in range(1, 23)] + ['chrX', 'chrY', 'chrM']
    # alts, unplaced and unlocalised contigs, decoys, HLA and EBV, and names that only start like a primary's
    others = ['chr1_KI270706v1_random', 'chrUn_KI270302v1', 'chr6_GL000250v2_alt', 'chrEBV', 'HLA-A*01:01:01:01']
    others += ['chr23', 'chr0', 'chrMT', '1', 'X']
    windows = [(chrom, 0, 100, '30.00') for chrom in primary + others]
    assert [row[0] for row in merge(windows)] == primary


def test_a_band_runs_from_its_lower_edge_up_to_the_next_and_the_top_band_has_no_upper_edge():
    windows = [
        ('chr1', 0, 100, '0.00'),  # [0,1)
        ('chr1', 100, 200, '0.98'),
        ('chr1', 200, 300, '1.00'),  # [1,5)
        ('chr1', 300, 400, '4.98'),
        ('chr1', 400, 500, '5.00'),  # [5,10)
        ('chr1', 500, 600, '300.00'),  # 300 and up
        ('chr1', 600, 700, '2000.00'),
    ]
    assert merge(windows) == [
        ('chr1', '0', '200', '0.49'),
        ('chr1', '200', '400', '2.99'),
        ('chr1', '400', '500', '5.00'),
        ('chr1', '500', '700', '1150.00'),
    ]


def test_the_bands_are_the_ones_given():
    windows = [('chr1', 0, 100, '10.00'), ('chr1', 100, 200, '45.00'), ('chr1', 200, 300, '50.00')]
    assert merge(windows, bands='0,50') == [('chr1', '0', '200', '27.50'), ('chr1', '200', '300', '50.00')]
