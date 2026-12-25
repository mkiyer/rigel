"""Near-end groups use annotated geometry only, with no count redistribution."""

import numpy as np
import pandas as pd
import pytest
from compare_counts import end_groups

from rigel.index import TranscriptIndex


def _index(rows):
    offsets = [0]
    starts, ends, records = [], [], []
    for name, ref, strand, exons, synthetic in rows:
        starts.extend(a for a, _ in exons)
        ends.extend(b for _, b in exons)
        offsets.append(len(starts))
        records.append(
            {
                "ref": ref,
                "strand": strand,
                "t_id": name,
                "start": exons[0][0],
                "end": exons[-1][1],
                "is_synthetic": synthetic,
            }
        )
    index = TranscriptIndex()
    index.t_df = pd.DataFrame(records)
    index._exon_csr_cache = (*[np.asarray(v, np.int32) for v in (offsets, starts, ends)], None)
    return index


def _groups(rows, tolerance=20):
    index = _index(rows)
    names = index.t_df["t_id"].to_numpy()
    groups = end_groups(index, tolerance)
    return {names[i]: names[group] for i, group in enumerate(groups) if group >= 0}


@pytest.mark.parametrize("shift", [1, 5, 20, 21])
@pytest.mark.parametrize("strand", [1, 2])
def test_both_ends_and_the_entire_chain_must_match(shift, strand):
    exons = [(0, 100), (200, 225), (300, 400)]
    rows = [
        ("z", "chr1", strand, exons, False),
        ("a", "chr1", strand, [(shift, 100), (200, 225), (300, 420)], False),
        ("b", "chr1", strand, [(0, 100), (200, 225), (300, 379)], False),
        ("e", "chr1", strand, [(0, 100), (201, 225), (300, 400)], False),
        ("f", "chr1", strand, [(0, 100), (200, 226), (300, 400)], False),
        ("j", "chr1", strand, [(0, 100), (300, 400)], False),
        ("r", "chr1", 3 - strand, exons, False),
        ("s", "chr2", strand, exons, False),
    ]
    expected = {"z": "a", "a": "a"} if shift <= 20 else {}
    for ordered in (rows, rows[::-1]):
        assert _groups(ordered) == expected


def test_single_exon_links_are_transitive_but_synthetic_bridges_do_not_count():
    rows = [
        (name, "chr1", 1, [(p, p + 100)], name == "bridge")
        for p, name in [(5, "z"), (10, "b"), (15, "c"), (20, "bridge"), (25, "a")]
    ]
    assert _groups(rows, 5) == {"b": "b", "z": "b", "c": "b"}
    assert _groups(rows, 4) == {}
    assert _groups(rows, 0) == {}


def test_missing_exons_cannot_masquerade_as_an_empty_intron_chain():
    index = _index([("z", "chr1", 1, [(0, 100)], False), ("a", "chr1", 1, [(1, 100)], False)])
    index.build_exon_csr()[0][1] = 0
    with pytest.raises(ValueError, match="without annotated exons"):
        end_groups(index, 20)
