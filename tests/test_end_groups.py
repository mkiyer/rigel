"""Near-end groups use annotated geometry only, with no count redistribution."""

import numpy as np
import pandas as pd
import pytest

from rigel.index import TranscriptIndex


def _index(rows, tolerance=20):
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
    index.manifest = {"build_flags": {"end_tolerance": tolerance}}
    index.t_df = pd.DataFrame(records)
    index._exon_csr_cache = (*[np.asarray(v, np.int32) for v in (offsets, starts, ends)], None)
    return index


def _groups(index):
    names = index.t_df["t_id"].to_numpy()
    return {names[i]: names[group] for i, group in enumerate(index.end_groups) if group >= 0}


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
        index = _index(ordered)
        assert _groups(index) == expected
        assert index.end_groups is index.end_groups
        assert not index.end_groups.flags.writeable


def test_single_exon_links_are_transitive_but_synthetic_bridges_do_not_count():
    rows = [
        (name, "chr1", 1, [(p, p + 100)], name == "bridge")
        for p, name in [(5, "z"), (10, "b"), (15, "c"), (20, "bridge"), (25, "a")]
    ]
    assert _groups(_index(rows, 5)) == {"b": "b", "z": "b", "c": "b"}
    assert _groups(_index(rows, 4)) == {}
    assert _groups(_index(rows, 0)) == {}


@pytest.mark.parametrize("fraction", [0.0, 0.001, 0.5, 0.999, 1.0])
def test_group_counts_add_without_altering_the_individual_estimates(fraction):
    from rigel.estimator import _group_totals

    index = _index(
        [
            ("z", "chr1", 1, [(0, 100)], False),
            ("a", "chr1", 1, [(1, 100)], False),
            ("r", "chr1", 1, [(1000, 1100)], False),
        ]
    )
    before = np.array([5000 * fraction, 5000 * (1 - fraction), 71])
    counts = before.copy()
    labels, totals = _group_totals(index.end_groups, index.t_df["t_id"].to_numpy(), counts)
    np.testing.assert_array_equal(labels, ["a", "a", "."])
    np.testing.assert_allclose(totals, [5000, 5000, 0])
    np.testing.assert_array_equal(counts, before)


def test_missing_exons_cannot_masquerade_as_an_empty_intron_chain():
    from rigel.index import IndexLoadError

    index = _index([("z", "chr1", 1, [(0, 100)], False), ("a", "chr1", 1, [(1, 100)], False)])
    index.build_exon_csr()[0][1] = 0
    with pytest.raises(IndexLoadError, match="without annotated exons"):
        _ = index.end_groups
