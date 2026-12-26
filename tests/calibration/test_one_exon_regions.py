"""Which regions an annotated transcript of one exon lies on, as an index says it: what tells the splice witness that RNA
there has no junction to splice at."""

from __future__ import annotations

import numpy as np
from _index_builder import build_test_index

from rigel.calibration.region_arrays import RegionArrays

#: (transcript, reference, strand, exons), 0-based and half-open. The two spliced ones have nascent spans of one exon.
TRANSCRIPTS = [
    ("spliced", "chrA", "+", [(1000, 1400), (3000, 3400)]),
    ("other", "chrA", "-", [(5000, 5400), (7000, 7300)]),
    ("over_an_exon", "chrA", "+", [(2800, 3600)]),
    ("against_it", "chrA", "-", [(1200, 2000)]),
    ("alone", "chrB", "-", [(900, 1500)]),
    ("cuts_it", "chrB", "+", [(1100, 1200), (2000, 2300)]),
]


def test_the_regions_a_transcript_of_one_exon_lies_on(tmp_path_factory):
    """On its own reference and strand, from its first base to its last, however the regions cut it. A spliced transcript
    covers none, and neither does the span that models its unspliced RNA."""
    gtf = "".join(
        f'{ref}\ttest\texon\t{a + 1}\t{b}\t.\t{strand}\t.\tgene_id "{name}"; transcript_id "{name}";\n'
        for name, ref, strand, exons in TRANSCRIPTS
        for a, b in exons
    )
    index = build_test_index(
        tmp_path_factory, gtf, name="one_exon", refs={"chrA": 9000, "chrB": 4000}
    )
    assert (index.t_df["is_synthetic"] & index.t_df["is_single_exon"]).any()
    regions = RegionArrays.from_index(index)
    want = np.zeros((regions.n_regions, 2), bool)
    for _, ref, strand, exons in TRANSCRIPTS:
        if len(exons) == 1:
            on = regions.ref_id == index.ref_name_to_id[ref]
            on &= (regions.start >= exons[0][0]) & (regions.end <= exons[0][1])
            assert on.sum() > 1
            want[on, "+-".index(strand)] = True
    np.testing.assert_array_equal(regions.one_exon, want)
