"""Schema invariants for :class:`rigel.scan_payload.AccumulatorPayload`, against the executable
specification in ``tests/native/_accumulator_reference.py``.

The payload is the boundary where the C++ tally becomes Python. Its field names are the specification's ``Tally``
field names, character for character, so every check reads the schema off `Tally` itself rather than off a
hand-written list that could drift. Alongside the field set: dtypes and column counts, the nested deferred CSR, the
QC and gap-census key sets, and the refusals (a wrong dtype, a missing denominator, a bank that disagrees with its
own counter), made at the door because the payload is also what a cached scan is rebuilt from.
"""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from _length_models import one_a_region
from rigel._bam_impl.testing import deferred_bank_of_parts
from rigel.scan_payload import (
    N_STRAND_COLUMNS,
    AccumulatorPayload,
    DeferredFragments,
    GapCensus,
    ScanQC,
)
from rigel.types import Strand

from native._accumulator_reference import (
    Accumulator,
    GapHypothesis,
    Partition,
    Tally,
)


#: Two references: chr1 with 4 region_bounds (3 regions, 2 boundaries) and chr2 with 3 (2 regions, 1 boundary). A third
#: reference has no region_bounds, which is legal and contributes nothing: the case where per-reference offset
#: arithmetic goes wrong if it is written as a plain subtraction.
REGION_BOUNDS_PER_REF = [[0, 100, 200, 600], [0, 500, 900], []]
MAX_LENGTH = 12

#: The deferred bank in the fixture is produced by the specification rather than hand-written, so the
#: nested CSR the payload validates is one the reference actually emits; a hand-written bank would be a
#: second encoding of the same layout, free to drift.
#:
#: Four fragments, because ``qc.deferred_undetermined_gap`` below is 4 and the payload refuses a bank
#: whose record count disagrees with the counter that describes it.
_DEFERRED_REGION_BOUNDS = [0, 100, 200, 300, 400, 500, 600]


def _deferred_bank(n_fragments: int = 4) -> dict[str, np.ndarray]:
    """``n_fragments`` deferred records, flattened exactly as ``Tally.deferred_arrays()`` specifies."""
    partition = Partition.from_region_bounds(
        [_DEFERRED_REGION_BOUNDS], region_types=[[0, 2, 1, 2, 1, 0]]
    )
    acc = Accumulator(partition, max_fragment_length=1000)
    for i in range(n_fragments):
        outcome = acc.deposit(
            0,
            100 + i,
            500,
            hypotheses=(GapHypothesis(((200, 300),), sj_strand=Strand.POS), GapHypothesis()),
        )
        assert outcome.value == "deferred_undetermined_gap", outcome
    return acc.tally.deferred_arrays()


def _gap_census(deferred: int = 4) -> dict[str, int]:
    """A census whose three ``gap_deferred_*`` sum to ``deferred`` — the partition the payload checks."""
    return {
        "gap_resolved_spliced": 7,
        "gap_deferred_rna_or_gdna": deferred,
        "gap_deferred_which_introns": 0,
        "gap_deferred_both": 0,
    }


def _deposited_lengths(total: int) -> np.ndarray:
    """A uint32[MAX_LENGTH + 1] histogram summing to exactly ``total``."""
    out = np.zeros(MAX_LENGTH + 1, dtype=np.uint32)
    out[MAX_LENGTH // 2] = total
    return out


def _ledger_bank(total: int) -> np.ndarray:
    """A flat uint32[n_regions x 2] region bank counting ``total`` fragments, all in the first column.

    ``region_start_count`` is the ledger: it counts each deposited fragment once, at its first covered base, so
    it must sum, over both columns, to ``qc.deposited``.
    """
    n_regions = sum(max(len(region_bounds) - 1, 0) for region_bounds in REGION_BOUNDS_PER_REF)
    out = np.zeros(n_regions * N_STRAND_COLUMNS, dtype=np.uint32)
    out[0] = total
    return out


def _calibration_dict(**overrides) -> dict:
    """A flat calibration dict shaped exactly as ``BamScanner::build_result`` emits one."""
    ref_region_bound_offsets = np.zeros(len(REGION_BOUNDS_PER_REF) + 1, np.int64)
    ref_region_offsets = np.zeros(len(REGION_BOUNDS_PER_REF) + 1, np.int64)
    ref_boundary_offsets = np.zeros(len(REGION_BOUNDS_PER_REF) + 1, np.int64)
    for f, region_bounds in enumerate(REGION_BOUNDS_PER_REF):
        ref_region_bound_offsets[f + 1] = ref_region_bound_offsets[f] + len(region_bounds)
        ref_region_offsets[f + 1] = ref_region_offsets[f] + max(len(region_bounds) - 1, 0)
        ref_boundary_offsets[f + 1] = ref_boundary_offsets[f] + max(len(region_bounds) - 2, 0)

    n_regions, n_boundaries, n_sj = (
        int(ref_region_offsets[-1]),
        int(ref_boundary_offsets[-1]),
        3,
    )
    ref_sj_offsets = np.asarray([0, 2, 3, 3], np.int64)

    cal = {
        "region_bounds": np.asarray(
            [c for region_bounds in REGION_BOUNDS_PER_REF for c in region_bounds], np.int64
        ),
        "ref_region_bound_offsets": ref_region_bound_offsets,
        "ref_region_offsets": ref_region_offsets,
        "ref_boundary_offsets": ref_boundary_offsets,
        "ref_sj_offsets": ref_sj_offsets,
        "region_contained_count": np.arange(n_regions * 2, dtype=np.uint32),
        # The ledger bank counts every deposited fragment once, so it cannot carry an arbitrary array: it
        # sums to 41, matching qc.deposited below.
        "region_start_count": _ledger_bank(41),
        "boundary_unspliced_count": np.arange(n_boundaries * 2, dtype=np.uint32),
        "boundary_unspliced_inv_length_sum": np.arange(n_boundaries, dtype=np.float64),
        "boundary_spliced_count": np.arange(n_boundaries * 2, dtype=np.uint32),
        # The conserved masses: one value per boundary, so `n_boundaries` and not `n_boundaries * 2`. A
        # fixture that gave them a strand axis would pass every value check and disagree with the emitter.
        "boundary_unspliced_mass": np.arange(n_boundaries, dtype=np.float64) * 29,
        "boundary_spliced_mass": np.arange(n_boundaries, dtype=np.float64) * 31,
        "sj_count": np.arange(n_sj * 2, dtype=np.uint32),
        "sj_inv_length_sum": np.arange(n_sj, dtype=np.float64),
        "sj_mass": np.arange(n_sj * 2, dtype=np.float64),
        "pool_lengths": np.arange(5 * (MAX_LENGTH + 1), dtype=np.int64),
        # Their lengths are the intergenic pool's, which is the first row above.
        "intergenic_fragments": one_a_region(np.arange(MAX_LENGTH + 1)).ravel(),
        # The unconditional histogram must bin exactly the deposited fragments, so this fixture cannot
        # carry an arbitrary array: 41 here, matching qc.deposited below.
        "deposited_lengths": _deposited_lengths(41),
        "qc": {
            "deposited": 41,
            "dropped_too_long": 1,
            "dropped_empty": 2,
            "dropped_strand_undefined": 3,
            "deferred_undetermined_gap": 4,
            "deferred_multiple_placements": 0,
        },
        "deferred": _deferred_bank(),
        "gap_resolution": _gap_census(),
        "n_strand_columns": N_STRAND_COLUMNS,
        "max_length": MAX_LENGTH,
        "n_refs": len(REGION_BOUNDS_PER_REF),
        "unique_unspliced_mismatches": 7,
        "unique_unspliced_bases": 3_500,
    }
    cal.update(overrides)
    return {"calibration": cal}


def _payload(**overrides) -> AccumulatorPayload:
    return AccumulatorPayload.from_scan_result(_calibration_dict(**overrides))


# ---------------------------------------------------------------------------
# the schema is the specification's Tally
# ---------------------------------------------------------------------------


def test_the_payload_carries_every_field_of_the_specifications_tally():
    """Read off ``Tally``, never written out here.

    The payload, the reference and the parity gate share one vocabulary precisely so that no mapping
    table exists to drift. A hand-written list in this test would be that table.
    """
    payload = _payload()
    for field in dataclasses.fields(Tally):
        assert hasattr(payload, field.name), (
            f"the payload has no {field.name!r}; it is a field of the specification's Tally, so either "
            f"the payload dropped it or the two vocabularies have diverged"
        )


def test_the_two_column_banks_are_reshaped_and_the_one_column_ones_are_not():
    payload = _payload()
    n_regions, n_boundaries, n_sj = payload.n_regions, payload.n_boundaries, payload.n_sj
    assert (n_regions, n_boundaries, n_sj) == (5, 3, 3)
    # The counts keep both genome-strand columns: the strand model is a Beta-Binomial over them.
    for name, rows in (
        ("region_contained_count", n_regions),
        ("boundary_unspliced_count", n_boundaries),
        ("boundary_spliced_count", n_boundaries),
        ("sj_count", n_sj),
        ("sj_mass", n_sj),
    ):
        assert getattr(payload, name).shape == (rows, N_STRAND_COLUMNS), name
    # The length moments and the conserved masses carry one column: which strand a read aligned to
    # carries no information on whether the molecule was gDNA or RNA, and every consumer summed the two.
    for name, rows in (
        ("boundary_unspliced_inv_length_sum", n_boundaries),
        ("boundary_unspliced_mass", n_boundaries),
        ("boundary_spliced_mass", n_boundaries),
        ("sj_inv_length_sum", n_sj),
    ):
        assert getattr(payload, name).shape == (rows,), name
    assert payload.region_start_count.shape == (n_regions, 2)
    assert payload.pool_lengths.shape == (5, MAX_LENGTH + 1)


def test_the_dtypes_are_the_specifications_dtypes():
    """Counts are uint32 and every fraction and mass is float64, and the payload must not silently
    change either.

    A count that arrives as int64 compares equal to the specification's uint32 by value, so a value-only
    check would pass while the schema had changed underneath it.

    Three ``Tally`` fields are not arrays (``qc`` and ``gap_resolution`` are dicts of counters and
    ``deferred`` is a list of records), and each is checked by its own test below. They are skipped by
    the type the reference holds, never by naming them here: a name would let a field that
    stopped being an array drop silently out of this gate.
    """
    payload = _payload()
    reference = Tally.zeros(n_regions=5, n_boundaries=3, n_sj=3, max_length=MAX_LENGTH)
    checked = 0
    for field in dataclasses.fields(Tally):
        expected = getattr(reference, field.name)
        if not isinstance(expected, np.ndarray):
            continue
        assert getattr(payload, field.name).dtype == expected.dtype, field.name
        checked += 1
    # The floor moves only when the schema moves, and then deliberately: a floor that drifted down on its
    # own would be this gate silently narrowing. A bank gaining a strand axis does not move it (that is one
    # array either way, and its shape is gated by the test above).
    assert checked >= 12, f"only {checked} arrays compared; the gate has narrowed"


def test_the_deferred_bank_is_int64_throughout_and_carries_the_specifications_arrays():
    """The side buffer's own schema check, since it is not one array and cannot join the loop above.

    One dtype for the whole bank, and it is ``int64`` even for the two strand columns — which are
    ``int32`` everywhere else in the scanner. A narrowing conversion at the ABI would compare equal by value
    and mask the change, so the dtype is checked.
    """
    payload = _payload()
    reference = Tally.zeros(n_regions=5, n_boundaries=3, n_sj=3, max_length=MAX_LENGTH)
    expected = set(reference.deferred_arrays())
    actual = {f.name for f in dataclasses.fields(payload.deferred)}
    assert actual == expected, (
        f"the payload's deferred bank carries {sorted(actual)}; the specification's flattening emits "
        f"{sorted(expected)}"
    )
    for name in sorted(expected):
        array = getattr(payload.deferred, name)
        assert array.dtype == np.int64, f"deferred.{name} has dtype {array.dtype}, expected int64"
    assert payload.deferred.n_fragments == payload.qc.deferred_undetermined_gap == 4
    assert payload.deferred.n_hypotheses == 8, "two hypotheses per deferred fragment"


def test_a_wrong_dtype_is_rejected_rather_than_coerced():
    """Checking the output dtype is not enough: ``ascontiguousarray(x, dtype=uint32)`` narrows an int64
    array, so a payload that *coerces* still reports the right dtype and passes a check on its own output,
    masking a C++ side that has stopped agreeing with the schema. So the wrong dtype has to arrive and be
    refused.
    """
    with pytest.raises(ValueError, match="region_contained_count.*dtype"):
        _payload(region_contained_count=np.arange(10, dtype=np.int64))
    with pytest.raises(ValueError, match="sj_inv_length_sum.*dtype"):
        _payload(sj_inv_length_sum=np.arange(6, dtype=np.uint32))


def test_a_length_histogram_of_the_wrong_dtype_is_rejected_rather_than_coerced():
    """The two length histograms are under the banks' contract: ``pool_lengths`` arrives int64 and
    ``deposited_lengths`` uint32, as the C++ emits them. A cast to those dtypes passes every check on the
    payload's own output whatever the C++ sent, so a narrowed or widened histogram must be refused."""
    pools = _calibration_dict()["calibration"]["pool_lengths"]
    with pytest.raises(ValueError, match="pool_lengths has dtype uint32"):
        _payload(pool_lengths=pools.astype(np.uint32))
    with pytest.raises(ValueError, match="deposited_lengths has dtype int64"):
        _payload(deposited_lengths=_deposited_lengths(41).astype(np.int64))


def test_a_missing_qc_denominator_is_rejected():
    """Every denominator has to be emitted, because every conservation statement downstream has to be able
    to name what it excluded. A denominator that silently arrives absent is a statement that cannot.
    """
    qc = dict(_calibration_dict()["calibration"]["qc"])
    del qc["deferred_undetermined_gap"]
    with pytest.raises(ValueError, match="deferred_undetermined_gap"):
        _payload(qc=qc)


def test_a_reference_with_no_region_bounds_contributes_nothing_to_any_axis():
    """The third reference is empty. Per-reference offsets written as a plain subtraction go negative."""
    payload = _payload()
    assert payload.ref_region_offsets[-1] == payload.ref_region_offsets[-2]
    assert payload.ref_boundary_offsets[-1] == payload.ref_boundary_offsets[-2]
    assert payload.n_refs == 3


# ---------------------------------------------------------------------------
# the QC denominators
# ---------------------------------------------------------------------------


def test_qc_is_typed_so_a_misspelled_denominator_raises():
    """Every denominator is emitted, and every conservation statement names its own. A dict would
    raise a KeyError on a typo at the call site; a dataclass raises at the boundary, and the field
    names are the specification's own."""
    payload = _payload()
    assert isinstance(payload.qc, ScanQC)
    assert payload.qc.deposited == 41
    assert payload.qc.deferred_undetermined_gap == 4
    with pytest.raises(AttributeError):
        _ = payload.qc.dropped_ambigous_path  # noqa: B018 — the typo is the test


def test_the_qc_fields_are_exactly_the_specifications_qc_keys():
    """Same argument as the Tally check: one vocabulary, and no list here to drift from it."""
    reference_keys = set(Tally.zeros(1, 0, 0, 1).qc)
    assert {f.name for f in dataclasses.fields(ScanQC)} == reference_keys


def test_the_gap_census_fields_are_exactly_the_specifications_keys():
    """Including the absence of ``gap_resolved_unspliced``.

    No fragment can enter that class: a spliced hypothesis removes bases the unspliced one keeps, so the
    unspliced path is always the longest and can never be the sole survivor. Reading the key set off the
    specification is what stops the class reappearing on one side only.
    """
    reference_keys = set(Tally.zeros(1, 0, 0, 1).gap_resolution)
    assert {f.name for f in dataclasses.fields(GapCensus)} == reference_keys
    assert "gap_resolved_unspliced" not in reference_keys


def test_a_missing_gap_census_subclass_is_rejected():
    """The subclasses are exhaustive by construction, so a missing one is a partition that does not close."""
    census = _gap_census()
    del census["gap_deferred_both"]
    with pytest.raises(ValueError, match="gap_deferred_both"):
        _payload(gap_resolution=census)


def test_a_deferred_bank_that_disagrees_with_its_own_counter_is_rejected():
    """The conservation half, refused at the door.

    ``deposited + deferred + dropped_* == offered`` is worth nothing if the deferred term is a number
    with no fragments behind it. The check lives at the payload boundary and not only in the
    accumulator's tests, because the payload is what a cached scan is rebuilt from, and a cache can be
    truncated, partially written, or produced by a build whose schema digest happened to collide.
    """
    with pytest.raises(ValueError, match="deferred bank holds 3 fragments"):
        _payload(deferred=_deferred_bank(3))
    with pytest.raises(ValueError, match="deferred bank holds 5 fragments"):
        _payload(deferred=_deferred_bank(5))
    with pytest.raises(ValueError, match="partition that does not close"):
        _payload(gap_resolution=_gap_census(deferred=3))
    assert _payload().deferred.n_fragments == 4  # the self-consistent one is accepted


def test_a_native_bank_holding_nothing_is_adopted_as_the_empty_arrays():
    """A library that holds nothing skips the drain, so its payload keeps the bank the scan handed over, and the
    readers of an undrained payload (the scan cache, the identity digest, the oracle) read arrays. The scan's native
    bank, empty, is adopted as :meth:`DeferredFragments.empty`: every offset array ``[0]``."""
    qc = dict(_calibration_dict()["calibration"]["qc"], deferred_undetermined_gap=0)
    payload = _payload(
        deferred=deferred_bank_of_parts(0), qc=qc, gap_resolution=_gap_census(deferred=0)
    )
    assert type(payload.deferred) is DeferredFragments
    assert payload.deferred.n_fragments == 0
    for name in (
        "placement_offsets",
        "observed_intron_offsets",
        "hypothesis_offsets",
        "hypothesis_intron_offsets",
    ):
        assert np.array_equal(getattr(payload.deferred, name), [0]), name


def test_a_truncated_deferred_csr_is_rejected_rather_than_indexed_off_the_end():
    """The second pass indexes every one of these arrays.

    A bank whose offsets outrun its values raises no error when it is read — it scores one fragment
    against another fragment's hypotheses, or reads zeros, and returns a plausible result. So the CSR is
    re-derived at the door, exactly as ``ref_region_offsets`` is.
    """
    bank = _deferred_bank()
    truncated = dict(bank) | {"hypothesis_introns": bank["hypothesis_introns"][:-2]}
    with pytest.raises(ValueError, match="hypothesis_intron_offsets.*ends at"):
        _payload(deferred=truncated)

    short_record = dict(bank) | {"start": bank["start"][:-1]}
    with pytest.raises(ValueError, match="deferred\\['start'\\] has 3 entries"):
        _payload(deferred=short_record)

    backwards = dict(bank) | {"hypothesis_offsets": bank["hypothesis_offsets"][::-1].copy()}
    with pytest.raises(ValueError, match="hypothesis_offsets"):
        _payload(deferred=backwards)

    widened = dict(bank) | {"ref": bank["ref"].astype(np.int32)}
    with pytest.raises(ValueError, match="deferred\\['ref'\\] has dtype int32"):
        _payload(deferred=widened)


def test_a_wrapping_offset_cannot_mask_a_backwards_step():
    # All four differences are positive in int64 arithmetic, even across max to min.
    limit = np.iinfo(np.int64)
    bank = _deferred_bank()
    bank["observed_intron_offsets"] = np.array([0, limit.max, limit.min, -1, 0], np.int64)
    with pytest.raises(ValueError, match="observed_intron_offsets.*decreases at 1"):
        _payload(deferred=bank)


def test_a_placement_with_no_hypothesis_is_rejected_even_when_the_record_has_two():
    bank = _deferred_bank()
    bank["placement_offsets"] = np.array([0, 2, 3, 4], np.int64)
    bank["hypothesis_offsets"][1] = 0
    with pytest.raises(ValueError, match="placement 0 carries 0 hypotheses"):
        DeferredFragments.from_dict(bank)


@pytest.mark.parametrize("offsets", [[1, 2, 3, 3], [0, 3, 2, 3]])
def test_the_junction_partition_must_start_at_zero_and_never_decrease(offsets):
    with pytest.raises(ValueError, match="ref_sj_offsets"):
        _payload(ref_sj_offsets=np.asarray(offsets, np.int64))


def test_a_deferred_record_with_fewer_than_two_hypotheses_is_rejected():
    """A fragment is deferred because two or more hypotheses survived.

    A record carrying one is a bank that lost the others, and the second pass would then "choose" from a
    set of one and deposit a path nothing supported — the exact outcome the deferral exists to prevent.
    """
    bank = _deferred_bank()
    # Drop the last record's second (unspliced) hypothesis, which carries no introns, so every other
    # array stays self-consistent and the only thing wrong is the run length: a bank that also broke the
    # CSR would be caught by the test above, and this one would pass for the wrong reason.
    lone = dict(bank) | {
        "hypothesis_offsets": np.asarray([0, 2, 4, 6, 7], np.int64),
        "hypothesis_sj_strand": bank["hypothesis_sj_strand"][:-1],
        "hypothesis_intron_offsets": bank["hypothesis_intron_offsets"][:-1],
    }
    with pytest.raises(ValueError, match="carries 1 hypotheses"):
        _payload(deferred=lone)


def test_a_ledger_bank_that_does_not_count_every_deposited_fragment_is_rejected():
    """``Σ region_start_count == qc.deposited``, refused at the door.

    The start bank's sum is the accumulator's one non-tautological invariant: it is checkable against a
    number the deposit counted independently, where an identity evaluated by re-running the deposit is
    satisfied by a broken replay. A bank one fragment off, in either direction, lost or invented a fragment.
    """
    for total in (40, 42):  # one short of qc.deposited = 41, and one too many
        with pytest.raises(ValueError, match=f"region_start_count sums to {total} but 41"):
            _payload(region_start_count=_ledger_bank(total))
    # a self-consistent bank is accepted wherever its fragments sit
    counts = np.zeros(10, np.uint32)  # 5 regions x 2 strand columns, flat as the C++ emits it
    counts[:3] = [10, 20, 11]
    payload = _payload(region_start_count=counts)
    assert int(payload.region_start_count.sum()) == payload.qc.deposited


# ---------------------------------------------------------------------------
# validation: every failure names both the observed and the expected value
# ---------------------------------------------------------------------------


def test_a_wrong_column_count_is_rejected():
    with pytest.raises(ValueError, match="n_strand_columns"):
        _payload(n_strand_columns=4)


def test_an_offset_array_of_the_wrong_length_is_rejected():
    with pytest.raises(ValueError, match="ref_region_offsets"):
        _payload(ref_region_offsets=np.zeros(2, np.int64))


def test_an_array_that_does_not_divide_by_its_axis_is_rejected():
    """The failure mode this catches is a payload silently reshaped to the wrong number of rows."""
    with pytest.raises(ValueError, match="region_contained_count"):
        _payload(region_contained_count=np.arange(7, dtype=np.uint32))


def test_the_offsets_must_agree_with_the_region_bound_axis_they_describe():
    """A reference contributing ``c`` region_bounds owns ``c-1`` regions and ``c-2`` boundaries. Re-derived here rather
    than trusted, because an offset array that merely has the right length can still be inconsistent."""
    bad = np.asarray(
        [0, 3, 5, 5], np.int64
    )  # chr1 claims 3 regions; 4 region_bounds means 3 — chr2 claims 2, ok
    bad[1] = 99
    with pytest.raises(ValueError, match="ref_region_offsets"):
        _payload(ref_region_offsets=bad)


# ---------------------------------------------------------------------------
# ownership
# ---------------------------------------------------------------------------


def test_the_payload_holds_views_and_does_not_copy():
    """``np.ascontiguousarray(x, dtype=D)`` is a no-op when the array already has dtype ``D``, so the
    payload holds views over the capsule-owned C++ heap and the payload object is the keep-alive. No
    defensive cast may be added: it would silently double peak memory on a whole-genome partition.
    """
    cal = _calibration_dict()
    payload = AccumulatorPayload.from_scan_result(cal)
    source = cal["calibration"]["region_start_count"]
    assert payload.region_start_count.base is source or payload.region_start_count is source, (
        "the payload copied an array whose dtype already matched — that doubles peak memory"
    )


def test_intergenic_fragments_that_are_not_the_intergenic_pool_are_rejected():
    """gDNA's length law is read from them, so a fragment lost, or one of another pool, would make it a law of something
    else."""
    good = _calibration_dict()["calibration"]["intergenic_fragments"]
    assert _payload().intergenic_fragments.shape == (np.arange(MAX_LENGTH + 1).sum(), 3)
    with pytest.raises(ValueError, match="are not those of the intergenic pool"):
        _payload(intergenic_fragments=good + (np.arange(good.size) == 2).astype(np.int32))
    with pytest.raises(ValueError, match="are not those of the intergenic pool"):
        _payload(intergenic_fragments=good[3:])
    with pytest.raises(ValueError, match="not three a fragment"):
        _payload(intergenic_fragments=good[:-1])
    with pytest.raises(ValueError, match="intergenic_fragments has dtype"):
        _payload(intergenic_fragments=good.astype(np.int64))


def test_a_deposited_lengths_histogram_that_does_not_bin_every_fragment_is_rejected():
    """Refused at the door: ``sum(deposited_lengths)`` must equal ``qc.deposited``.

    This histogram is the anchor of every fragment-length law in the tool, so an off-by-N silently
    misstates how often a length occurs against the pools it anchors: the histogram must bin exactly
    the deposited fragments, in the pools' own frame. The check lives at the payload boundary because
    the payload is what a cached scan is rebuilt from.
    """
    n = MAX_LENGTH + 1
    with pytest.raises(ValueError, match="deposited_lengths sums to"):
        _payload(deposited_lengths=_deposited_lengths(40))  # one short of qc.deposited = 41
    with pytest.raises(ValueError, match="deposited_lengths sums to"):
        _payload(deposited_lengths=_deposited_lengths(42))  # one too many
    with pytest.raises(ValueError, match="deposited_lengths has shape"):
        _payload(deposited_lengths=np.zeros(n - 1, dtype=np.uint32))
    # the self-consistent one is accepted
    assert int(_payload().deposited_lengths.sum()) == 41
