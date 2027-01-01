"""`rigel.annotate` — writing the scanner's per-fragment decisions back out as BAM tags.

The annotation table itself: what it stores per fragment, the canonical ZF values, and the category
a transcript's win is stamped with. Then the writer, through a real `run_pipeline`: the annotated
BAM must be valid, its tag values must lie in their domains, a transcript's win must read annotated
or nascent as the output tables do, its per-class counts must agree with the run's own, and it must
preserve every input record and its collation, multimappers included, because an annotated BAM that
silently drops records is not the same library the numbers describe; a filtered passthrough record
carries none of its tags.
"""

import shutil
from collections import defaultdict

import numpy as np
import pytest

from _two_genes import three_pairs, two_gene_index

from rigel.annotate import (
    AF_ANNOTATED,
    AF_ANNOTATED_BIT,
    AF_GDNA_BIT,
    AF_GDNA_EM,
    AF_GDNA_INTERGENIC,
    AF_INTERGENIC_BIT,
    AF_MULTIMAPPER_DROP,
    AF_MULTIMAPPER_DROP_BIT,
    AF_NASCENT,
    AF_NASCENT_BIT,
    AF_RESOLVED_BIT,
    AF_UNRESOLVED,
    AnnotationTable,
    winner_flags,
)


# Set of the only legitimate ZF outputs produced by rigel.
VALID_ZF_VALUES = {
    AF_UNRESOLVED,
    AF_ANNOTATED,
    AF_NASCENT,
    AF_GDNA_EM,
    AF_GDNA_INTERGENIC,
    AF_MULTIMAPPER_DROP,
}

#: Bits 3 and 6 are unused: another ZF layout gives them meanings (a single-exon or synthetic-span winner, a
#: chimera call), so a value carrying either reads only under that layout, and none is written.
UNUSED_BITS = 0x08 | 0x40

#: Every bit the table names; a ZF value carries no other.
NAMED_BITS = (
    AF_RESOLVED_BIT
    | AF_ANNOTATED_BIT
    | AF_GDNA_BIT
    | AF_NASCENT_BIT
    | AF_INTERGENIC_BIT
    | AF_MULTIMAPPER_DROP_BIT
)


def _assert_zf_invariants(zf: int) -> None:
    """Assert the four ZF invariants `rigel.annotate` states, and that no bit outside its table is set."""
    is_resolved = bool(zf & AF_RESOLVED_BIT)
    is_annotated = bool(zf & AF_ANNOTATED_BIT)
    is_gdna = bool(zf & AF_GDNA_BIT)
    is_nascent = bool(zf & AF_NASCENT_BIT)
    is_interg = bool(zf & AF_INTERGENIC_BIT)
    is_mm_drop = bool(zf & AF_MULTIMAPPER_DROP_BIT)
    n_kind = int(is_annotated) + int(is_gdna) + int(is_nascent)

    # 1: resolved XOR mm_dropped — every stamped record is exactly one or the other (the unresolved
    #    sentinel ZF=0 also satisfies this: neither side is set).
    assert not (is_resolved and is_mm_drop), f"ZF={zf:#x}: resolved AND dropped bits both set"
    # 2: a winner-kind bit only when resolved, and then exactly one
    if is_resolved:
        assert n_kind == 1, f"ZF={zf:#x}: resolved but {n_kind} winner-kind bits set"
    else:
        assert n_kind == 0, f"ZF={zf:#x}: winner-kind bit set without is_resolved"
    # 3: intergenic -> resolved, and gDNA: an intergenic fragment is unspliced
    if is_interg:
        assert is_resolved and is_gdna and not (is_annotated or is_nascent), (
            f"ZF={zf:#x}: is_intergenic misplaced"
        )
    # 4: the unused bits are never set, nor any bit the table does not name
    assert not zf & UNUSED_BITS, f"ZF={zf:#x}: an unused bit (0x08, 0x40) is set"
    assert not zf & ~NAMED_BITS, f"ZF={zf:#x}: a bit outside the table is set"


# =====================================================================
# Unit tests: AnnotationTable
# =====================================================================


class TestAnnotationTable:
    """Tests for the AnnotationTable data structure."""

    def test_create_empty(self):
        tbl = AnnotationTable.create(100)
        assert tbl.size == 0
        assert tbl.frag_ids.size == tbl.hit.size == 100

    @staticmethod
    def _rows(n: int, start: int = 0) -> dict:
        ids = np.arange(start, start + n)
        return dict(
            frag_ids=ids.astype(np.int64),
            best_tids=ids.astype(np.int32),
            best_gids=np.zeros(n, np.int32),
            tx_flags=np.full(n, AF_ANNOTATED, np.uint8),
            posteriors=np.full(n, 0.95, np.float32),
            frag_classes=np.zeros(n, np.int8),
            n_candidates=np.full(n, 3, np.int16),
        )

    def test_add_batch(self):
        tbl = AnnotationTable.create(10)
        tbl.add_batch(**self._rows(1, start=42))
        assert tbl.size == 1
        assert tbl.frag_ids[0] == 42
        assert tbl.best_tid[0] == 42
        assert tbl.best_gid[0] == 0
        assert tbl.tx_flags[0] == AF_ANNOTATED
        assert abs(tbl.posterior[0] - 0.95) < 0.01
        assert tbl.frag_class[0] == 0
        assert tbl.n_candidates[0] == 3
        assert tbl.locus_id[0] == -1  # left for write_annotated_bam to fill

    def test_zf_canonical_values(self):
        """All canonical ZF values satisfy the invariants, and none sets an unused bit (0x08, 0x40)."""
        # Documented composed values
        assert AF_UNRESOLVED == 0x00
        assert AF_ANNOTATED == 0x03
        assert AF_NASCENT == 0x11
        assert AF_GDNA_EM == 0x05
        assert AF_GDNA_INTERGENIC == 0x25
        assert AF_MULTIMAPPER_DROP == 0x80
        # All canonical values satisfy the invariants, which include the unused bits' absence
        for v in VALID_ZF_VALUES:
            _assert_zf_invariants(v)
        # Resolved-ness is coherent
        assert AF_ANNOTATED & AF_RESOLVED_BIT
        assert AF_NASCENT & AF_RESOLVED_BIT
        assert AF_GDNA_EM & AF_RESOLVED_BIT
        assert AF_GDNA_INTERGENIC & AF_RESOLVED_BIT
        assert not (AF_MULTIMAPPER_DROP & AF_RESOLVED_BIT)

    def test_a_transcript_win_is_annotated_or_nascent(self):
        """A transcript's win reads as the output tables report its RNA: a synthetic span's is nascent
        (0x11), every reference transcript's annotated (0x03), single-exon included, so the helper takes
        only ``is_synthetic``."""
        assert (AF_ANNOTATED, AF_NASCENT) == (0x03, 0x11)
        is_synthetic = np.array([False, True, False, True])
        flags = winner_flags(is_synthetic)
        assert flags.dtype == np.uint8
        np.testing.assert_array_equal(flags, [AF_ANNOTATED, AF_NASCENT, AF_ANNOTATED, AF_NASCENT])
        for v in flags.tolist():
            _assert_zf_invariants(v)
        assert winner_flags(np.zeros(0, dtype=bool)).dtype == np.uint8


# =====================================================================
# Integration test: annotated BAM via run_pipeline
# =====================================================================

pytestmark_scenario = pytest.mark.skipif(
    shutil.which("minimap2") is None or shutil.which("samtools") is None,
    reason="minimap2 and/or samtools not found in PATH",
)


@pytest.fixture
def scenario(tmp_path):
    from rigel.sim import Scenario

    sc = Scenario(
        "annot_bam_test",
        genome_length=8000,
        seed=42,
        work_dir=tmp_path / "annot_bam",
    )
    # Spliced gene for strand training + deterministic unambig
    sc.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(500, 1000), (1500, 2000)], "abundance": 80},
        ],
    )
    # Second gene for EM-routed isoform ambiguity
    sc.add_gene(
        "g2",
        "+",
        [
            {"t_id": "t2", "exons": [(3000, 3500), (4000, 4500)], "abundance": 40},
            {
                "t_id": "t3",
                "exons": [(3000, 3500), (4000, 4500), (5000, 5500)],
                "abundance": 40,
            },
        ],
    )
    yield sc
    sc.cleanup()


@pytest.fixture
def winner_kinds_scenario(tmp_path):
    """One of each kind of transcript a fragment can be won by: a multi-exon transcript nothing covers, so
    the index adds a synthetic span over it; a single-exon transcript covering its multi-exon sibling's
    span, so there is no synthetic span there; and a single-exon transcript alone."""
    from rigel.sim import Scenario

    sc = Scenario(
        "annot_winner_kinds",
        genome_length=8000,
        seed=42,
        work_dir=tmp_path / "winner_kinds",
    )
    sc.add_gene(
        "g1", "+", [{"t_id": "t_multi", "exons": [(500, 1000), (1500, 2000)], "abundance": 60}]
    )
    sc.add_gene(
        "g2",
        "+",
        [
            {"t_id": "t_sibling", "exons": [(3000, 3400), (3800, 4200)], "abundance": 30},
            {"t_id": "t_cover", "exons": [(3000, 4200)], "abundance": 30},
        ],
    )
    sc.add_gene("g3", "+", [{"t_id": "t_single", "exons": [(5500, 6500)], "abundance": 60}])
    yield sc
    sc.cleanup()


def _record_key(r):
    """A BAM record's identity, qname, flag, reference and position, so duplicates count even when tags differ."""
    return (r.query_name, int(r.flag), int(r.reference_id), int(r.reference_start))


@pytestmark_scenario
class TestAnnotatedBamIntegration:
    """End-to-end: scenario → run_pipeline with annotated_bam_path."""

    def test_annotated_bam_produced(self, scenario, tmp_path):
        """run_pipeline with annotated_bam_path writes a valid BAM."""
        import pysam
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.sim import ReadSimConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = scenario.build(
            n_fragments=200,
            sim_config=sim_config,
        )

        annotated_bam = tmp_path / "annotated.bam"
        run_pipeline(
            result.bam_path,
            result.index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(sj_strand_tag="ts"),
                annotated_bam_path=annotated_bam,
            ),
        )

        # Verify the annotated BAM exists and has records
        assert annotated_bam.exists(), "Annotated BAM not created"
        bam = pysam.AlignmentFile(str(annotated_bam), "rb")
        records = list(bam.fetch(until_eof=True))
        bam.close()
        assert len(records) > 0, "Annotated BAM is empty"

        # Every record should have the expected tags
        expected_tags = {"ZT", "ZG", "ZR", "ZF", "ZW", "ZC", "ZH", "ZN", "ZS"}
        for rec in records:
            tags_present = {t[0] for t in rec.get_tags()}
            missing = expected_tags - tags_present
            assert not missing, f"Record {rec.query_name} missing tags: {missing}"

        # Check tag value types
        rec = records[0]
        assert isinstance(rec.get_tag("ZT"), str)
        assert isinstance(rec.get_tag("ZG"), str)
        assert isinstance(rec.get_tag("ZR"), str)
        assert isinstance(rec.get_tag("ZF"), int)
        assert isinstance(rec.get_tag("ZW"), float)
        assert isinstance(rec.get_tag("ZC"), str)
        assert isinstance(rec.get_tag("ZH"), int)
        assert isinstance(rec.get_tag("ZN"), int)
        assert isinstance(rec.get_tag("ZS"), str)

        # ZF values must be one of the canonical outputs, and every
        # value must satisfy the invariants.
        for rec in records:
            zf = rec.get_tag("ZF")
            assert zf in VALID_ZF_VALUES, f"Invalid ZF: {zf:#x}"
            _assert_zf_invariants(zf)

        # ZC values: pre-EM ambiguity enum + "." for non-EM records.
        valid_zc = {"unambig", "ambig_same_strand", "ambig_opp_strand", "multimapper", "."}
        for rec in records:
            zc = rec.get_tag("ZC")
            assert zc in valid_zc, f"Unexpected ZC value: {zc!r}"

        # ZS values: every SpliceType, lower-cased, or "unknown".
        from rigel.splice import SpliceType

        valid_zs = {st.name.lower() for st in SpliceType} | {"unknown"}
        for rec in records:
            zs = rec.get_tag("ZS")
            assert zs in valid_zs, f"Unexpected ZS value: {zs!r}"

        # ZH should be 0 or 1
        for rec in records:
            assert rec.get_tag("ZH") in (0, 1)

        # ZW should be in [0, 1]
        for rec in records:
            w = rec.get_tag("ZW")
            assert 0.0 <= w <= 1.0 + 1e-6, f"ZW out of range: {w}"

        # At least some records should have transcript assignment (ZF & 1 set)
        transcript_records = [r for r in records if (r.get_tag("ZF") & AF_RESOLVED_BIT)]
        assert len(transcript_records) > 0, "No resolved assignments found"

    def test_annotated_bam_counts_match(self, scenario, tmp_path):
        """Pipeline counts are identical with and without annotation."""
        from rigel.sim import ReadSimConfig
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = scenario.build(
            n_fragments=200,
            sim_config=sim_config,
        )

        base_config = PipelineConfig(
            em=EMConfig(seed=42, assignment_mode="fractional"),
            scan=BamScanConfig(sj_strand_tag="ts"),
        )

        # Run without annotation
        pr1 = run_pipeline(result.bam_path, result.index, config=base_config)
        counts1 = pr1.estimator.get_counts_df(result.index)

        # Run with annotation
        annotated_bam = tmp_path / "annotated.bam"
        from dataclasses import replace as _replace

        annot_config = _replace(base_config, annotated_bam_path=annotated_bam)
        pr2 = run_pipeline(
            result.bam_path,
            result.index,
            config=annot_config,
        )
        counts2 = pr2.estimator.get_counts_df(result.index)

        # Counts should be identical (annotation doesn't change quantification)
        np.testing.assert_array_almost_equal(
            counts1["count"].values,
            counts2["count"].values,
            decimal=6,
            err_msg="Annotation mode changed count totals",
        )

    def test_annotated_bam_preserves_records_and_collation(self, scenario, tmp_path):
        """Annotated BAM must contain exactly the same records as input
        and must remain collated (qnames grouped contiguously).

        This is a contract for downstream tools: rigel accepts collated
        BAM in and produces collated BAM out with no record drops or
        duplications.
        """
        import pysam
        from collections import Counter
        from rigel.sim import ReadSimConfig
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = scenario.build(n_fragments=500, sim_config=sim_config)

        annotated_bam = tmp_path / "annotated.bam"
        run_pipeline(
            result.bam_path,
            result.index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(sj_strand_tag="ts"),
                annotated_bam_path=annotated_bam,
            ),
        )

        # ---- 1. Record-count parity ----
        with pysam.AlignmentFile(str(result.bam_path), "rb") as fin:
            in_records = [_record_key(r) for r in fin.fetch(until_eof=True)]
        with pysam.AlignmentFile(str(annotated_bam), "rb") as fout:
            out_records = [_record_key(r) for r in fout.fetch(until_eof=True)]

        assert len(out_records) == len(in_records), (
            f"Record count changed: in={len(in_records)} out={len(out_records)}"
        )

        # Same multiset (no drops, no duplications)
        assert Counter(in_records) == Counter(out_records), (
            "Annotated BAM does not contain exactly the same records as input"
        )

        # ---- 2. Collation preservation ----
        # A collated BAM has each qname appearing in a single contiguous
        # run. Equivalent to: number of distinct qname runs equals
        # number of distinct qnames.
        def _qname_runs(records):
            runs = 0
            prev = object()
            for r in records:
                qn = r[0]
                if qn != prev:
                    runs += 1
                    prev = qn
            return runs

        n_unique_qnames = len({r[0] for r in out_records})
        n_runs = _qname_runs(out_records)
        assert n_runs == n_unique_qnames, (
            f"Annotated BAM is not collated: {n_runs} qname runs vs {n_unique_qnames} unique qnames"
        )

    def test_annotated_bam_preserves_records_with_multimappers(self, scenario, tmp_path):
        """Record-identity preservation under NH>1 multimappers.

        Simulates a standard scenario, then fabricates NH=2 cross-mapped
        secondary alignments for a subset of read pairs, so the writer pairs
        every R1 place with every R2 place and a record joins several hits.
        The output BAM must still contain exactly the same multiset of
        records as the augmented input.
        """
        import pysam
        from collections import Counter
        from rigel.sim import ReadSimConfig
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = scenario.build(n_fragments=200, sim_config=sim_config)

        # Augment the BAM: add NH=2 secondary alignments for a subset
        # of primary records at a different ref position, so each R1
        # place pairs with each R2 place.
        augmented = tmp_path / "augmented.bam"
        with pysam.AlignmentFile(str(result.bam_path), "rb") as fin:
            header = fin.header
            records = list(fin.fetch(until_eof=True))

        # Group by qname (input is collated) and set NH=2 on every
        # record of a subset, then append a secondary copy per record.
        from collections import defaultdict

        by_qname = defaultdict(list)
        for r in records:
            by_qname[r.query_name].append(r)
        qnames = list(by_qname.keys())
        # Pick 10 fragments to turn into multimappers
        mm_qnames = set(qnames[:10])

        augmented_records = []
        for qn, recs in by_qname.items():
            if qn in mm_qnames and len(recs) >= 2:
                # Stamp NH=2 on primaries and add a secondary copy
                # at an offset genomic position on the same ref.
                new_group = []
                for r in recs:
                    r.set_tag("NH", 2)
                    new_group.append(r)
                for r in recs:
                    sec = r.__copy__()
                    sec.flag = r.flag | 0x100  # mark secondary
                    sec.reference_start = max(0, r.reference_start + 500)
                    sec.set_tag("NH", 2)
                    new_group.append(sec)
                augmented_records.extend(new_group)
            else:
                augmented_records.extend(recs)

        with pysam.AlignmentFile(str(augmented), "wb", header=header) as fout:
            for r in augmented_records:
                fout.write(r)

        annotated_bam = tmp_path / "annotated_mm.bam"
        run_pipeline(
            augmented,
            result.index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(
                    sj_strand_tag="ts",
                    include_multimap=True,
                ),
                annotated_bam_path=annotated_bam,
            ),
        )

        with pysam.AlignmentFile(str(augmented), "rb") as fin:
            in_keys = [_record_key(r) for r in fin.fetch(until_eof=True)]
        with pysam.AlignmentFile(str(annotated_bam), "rb") as fout:
            out_keys = [_record_key(r) for r in fout.fetch(until_eof=True)]

        assert len(out_keys) == len(in_keys), (
            f"Multimapper record count changed: in={len(in_keys)} out={len(out_keys)}"
        )
        assert Counter(in_keys) == Counter(out_keys), (
            "Multimapper annotated BAM does not preserve input records "
            "exactly (drops or duplicates detected)."
        )

        # Collation check
        def _qname_runs(keys):
            runs, prev = 0, object()
            for k in keys:
                if k[0] != prev:
                    runs += 1
                    prev = k[0]
            return runs

        assert _qname_runs(out_keys) == len({k[0] for k in out_keys}), (
            "Multimapper annotated BAM is not collated"
        )

    def test_a_filtered_passthrough_record_carries_no_tag(self, scenario, tmp_path):
        """Filtered pass-through records (QCFAIL etc.) receive no Z*
        tags.  Augment the input BAM with a QCFAIL record and verify
        the output preserves it verbatim without tags.
        """
        import pysam
        from rigel.sim import ReadSimConfig
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = scenario.build(n_fragments=100, sim_config=sim_config)

        # Clone a primary record and flip the QCFAIL bit.
        augmented = tmp_path / "aug_qcfail.bam"
        with pysam.AlignmentFile(str(result.bam_path), "rb") as fin:
            header = fin.header
            records = list(fin.fetch(until_eof=True))
        target = records[0]
        qc = target.__copy__()
        qc.query_name = "QCFAIL_SENTINEL"
        qc.flag = qc.flag | 0x200  # BAM_FQCFAIL
        # Prepend so it is clearly outside any existing qname group
        records.insert(0, qc)
        with pysam.AlignmentFile(str(augmented), "wb", header=header) as fout:
            for r in records:
                fout.write(r)

        annotated_bam = tmp_path / "annotated_qcfail.bam"
        run_pipeline(
            augmented,
            result.index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(sj_strand_tag="ts"),
                annotated_bam_path=annotated_bam,
            ),
        )

        with pysam.AlignmentFile(str(annotated_bam), "rb") as fout:
            qc_out = [r for r in fout.fetch(until_eof=True) if r.query_name == "QCFAIL_SENTINEL"]
        assert len(qc_out) == 1, f"QCFAIL sentinel not preserved: found {len(qc_out)} copies"
        tags = {t[0] for t in qc_out[0].get_tags()}
        # Filtered pass-through records get no rigel annotations
        for tag in ("ZT", "ZG", "ZF"):
            assert tag not in tags, f"Filtered pass-through record carries {tag}; should not"

    # =================================================================
    # ZF: outcome-specific stamping
    # =================================================================

    def test_zf_invariants_and_zc_domain_hold_over_fixture(self, scenario, tmp_path):
        """Every annotated record satisfies the ZF invariants, and ZC is the input-ambiguity class or,
        on a template withheld with no usable alignment (ZF 0), its reason; never ``intergenic``.
        """
        import pysam
        from rigel.sim import ReadSimConfig
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = scenario.build(n_fragments=300, sim_config=sim_config)

        annotated_bam = tmp_path / "annotated_inv.bam"
        run_pipeline(
            result.bam_path,
            result.index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(sj_strand_tag="ts"),
                annotated_bam_path=annotated_bam,
            ),
        )

        allowed_zc = {"unambig", "ambig_same_strand", "ambig_opp_strand", "multimapper", "."}
        withheld_zc = {"unpaired", "unannotated_splice", "off_index", "chimeric", "unobservable"}

        with pysam.AlignmentFile(str(annotated_bam), "rb") as fout:
            for rec in fout.fetch(until_eof=True):
                if not rec.has_tag("ZF"):
                    continue  # filtered pass-through
                zf = rec.get_tag("ZF")
                assert zf in VALID_ZF_VALUES, f"Unexpected ZF={zf:#x} on {rec.query_name}"
                _assert_zf_invariants(zf)
                zc = rec.get_tag("ZC")
                assert zc in allowed_zc or (zf == 0 and zc in withheld_zc), (
                    f"ZC={zc!r} with ZF={zf:#x} on {rec.query_name}"
                )
                assert zc != "intergenic", "ZC carries a terminal outcome ZF already states"

    @staticmethod
    def _annotate_with_intergenic_sentinel(scenario, tmp_path, *, spliced: bool):
        """Run the pipeline over the scenario's library plus one pair moved to 6,000, past every transcript
        (genome 8,000, genes end by 5,500), and return the sentinel's annotated records. The donor pair is
        spliced (a CIGAR with an N) or not, as requested."""
        from collections import defaultdict

        import pysam
        from rigel.sim import ReadSimConfig
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = scenario.build(n_fragments=200, sim_config=sim_config)
        with pysam.AlignmentFile(str(result.bam_path), "rb") as fin:
            header = fin.header
            records = list(fin.fetch(until_eof=True))
        by_qname = defaultdict(list)
        for r in records:
            by_qname[r.query_name].append(r)
        donor = next(
            rs
            for rs in by_qname.values()
            if len(rs) >= 2
            and not any(r.is_secondary for r in rs)
            and any("N" in (r.cigarstring or "") for r in rs) == spliced
        )
        sentinel = []
        for r in donor:
            c = r.__copy__()
            c.query_name = "INTERGENIC_SENTINEL"
            c.reference_start = 6000
            for tag in ("XS", "ts", "NH", "HI"):
                try:
                    c.set_tag(tag, None)
                except Exception:
                    pass
            sentinel.append(c)
        augmented = tmp_path / "aug_intergenic.bam"
        with pysam.AlignmentFile(str(augmented), "wb", header=header) as fout:
            for r in sentinel + records:
                fout.write(r)
        annotated_bam = tmp_path / "annotated_intergenic.bam"
        pr = run_pipeline(
            augmented,
            result.index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(sj_strand_tag="ts"),
                annotated_bam_path=annotated_bam,
            ),
        )
        with pysam.AlignmentFile(str(annotated_bam), "rb") as fout:
            out = [r for r in fout.fetch(until_eof=True) if r.query_name == "INTERGENIC_SENTINEL"]
        assert len(out) >= 1, "Intergenic sentinel lost in output"
        return out, pr.stats

    def test_zf_intergenic_marked_gdna(self, scenario, tmp_path):
        """An unspliced read pair no transcript holds is stamped with the deterministic gDNA fast-path bits on
        ZF (is_resolved & is_gdna & is_intergenic) and ZC=".", and counted as unspliced intergenic."""
        sentinel, stats = self._annotate_with_intergenic_sentinel(scenario, tmp_path, spliced=False)
        for rec in sentinel:
            zf = rec.get_tag("ZF")
            assert zf == AF_GDNA_INTERGENIC, (
                f"Intergenic record should have ZF=AF_GDNA_INTERGENIC "
                f"({AF_GDNA_INTERGENIC:#x}), got {zf:#x}"
            )
            _assert_zf_invariants(zf)
            assert zf & AF_GDNA_BIT, "Intergenic should set is_gdna bit"
            assert zf & AF_INTERGENIC_BIT, "Intergenic should set is_intergenic bit"
            assert rec.get_tag("ZC") == "."
        assert stats.n_intergenic >= 1

    def test_zf_spliced_intergenic_withheld(self, scenario, tmp_path):
        """A spliced read pair that no annotated transcript holds is withheld (the annotated-path rule): ZF 0, ZC
        ``unannotated_splice``, and nothing counted intergenic."""
        sentinel, stats = self._annotate_with_intergenic_sentinel(scenario, tmp_path, spliced=True)
        for rec in sentinel:
            assert rec.get_tag("ZF") == AF_UNRESOLVED
            assert rec.get_tag("ZC") == "unannotated_splice"
        assert stats.n_withheld_unannotated_splice >= 1

    def test_zf_multimapper_dropped_without_include_multimap(self, scenario, tmp_path):
        """When --no-include-multimap drops a multimapper, ZF is
        AF_MULTIMAPPER_DROP and ZC is '.'.
        """
        import pysam
        from collections import defaultdict
        from rigel.sim import ReadSimConfig
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = scenario.build(n_fragments=100, sim_config=sim_config)

        # Augment: turn one qname group into an NH=2 multimapper.
        augmented = tmp_path / "aug_mm_drop.bam"
        with pysam.AlignmentFile(str(result.bam_path), "rb") as fin:
            header = fin.header
            records = list(fin.fetch(until_eof=True))

        by_qname = defaultdict(list)
        for r in records:
            by_qname[r.query_name].append(r)
        victim_qname = next(qn for qn, rs in by_qname.items() if len(rs) >= 2)
        out_records = []
        for qn, recs in by_qname.items():
            if qn == victim_qname:
                group = []
                for r in recs:
                    r.set_tag("NH", 2)
                    group.append(r)
                for r in recs:
                    sec = r.__copy__()
                    sec.flag = r.flag | 0x100
                    sec.reference_start = max(0, r.reference_start + 500)
                    sec.set_tag("NH", 2)
                    group.append(sec)
                out_records.extend(group)
            else:
                out_records.extend(recs)

        with pysam.AlignmentFile(str(augmented), "wb", header=header) as fout:
            for r in out_records:
                fout.write(r)

        annotated_bam = tmp_path / "annotated_mm_drop.bam"
        run_pipeline(
            augmented,
            result.index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(
                    sj_strand_tag="ts",
                    include_multimap=False,
                ),
                annotated_bam_path=annotated_bam,
            ),
        )

        with pysam.AlignmentFile(str(annotated_bam), "rb") as fout:
            victim_out = [r for r in fout.fetch(until_eof=True) if r.query_name == victim_qname]

        assert len(victim_out) >= 1, "Dropped-multimapper qname lost from output"
        for rec in victim_out:
            zf = rec.get_tag("ZF")
            assert zf == AF_MULTIMAPPER_DROP, (
                f"Dropped multimapper should have ZF=AF_MULTIMAPPER_DROP "
                f"({AF_MULTIMAPPER_DROP:#x}), got {zf:#x}"
            )
            _assert_zf_invariants(zf)
            assert not (zf & AF_RESOLVED_BIT)
            assert rec.get_tag("ZC") == "."

    def test_zf_names_the_category_of_the_winning_transcript(self, winner_kinds_scenario, tmp_path):
        """ZF names a transcript's win as the output tables report its RNA: every reference transcript's
        fragments read annotated (0x03), single-exon included, alone or covering its sibling's span, and a
        synthetic span's read nascent (0x11); no record sets an unused bit. The single-exon and span
        fragments are unspliced, so the EM decides them; the multi-exon
        transcripts' spliced ones are also decided on the deterministic path, so both stamp sites are read.
        """
        import pysam
        from rigel.sim import ReadSimConfig
        from rigel.config import EMConfig, PipelineConfig, BamScanConfig
        from rigel.pipeline import run_pipeline

        sim_config = ReadSimConfig(
            frag_mean=200,
            frag_std=30,
            frag_min=80,
            frag_max=450,
            read_length=100,
            strand_specificity=1.0,
            seed=42,
        )
        result = winner_kinds_scenario.build(
            n_fragments=600, sim_config=sim_config, nascent_abundance=60
        )

        annotated_bam = tmp_path / "annotated_kinds.bam"
        run_pipeline(
            result.bam_path,
            result.index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(sj_strand_tag="ts"),
                annotated_bam_path=annotated_bam,
            ),
        )

        t_df = result.index.t_df
        spans = set(t_df.loc[t_df["is_synthetic"].astype(bool), "t_id"])
        annotated = {"t_multi", "t_sibling", "t_cover", "t_single"}
        stamped = defaultdict(set)  # winning transcript -> the ZF values its records carry
        # winners the deterministic path stamped: only it writes ZC unambig with ZS spliced_annot
        deterministic = set()
        with pysam.AlignmentFile(str(annotated_bam), "rb") as fout:
            for rec in fout.fetch(until_eof=True):
                if not rec.has_tag("ZF"):
                    continue  # filtered pass-through
                zf = rec.get_tag("ZF")
                _assert_zf_invariants(zf)
                if rec.get_tag("ZI") >= 0:
                    stamped[rec.get_tag("ZT")].add(zf)
                    if (rec.get_tag("ZC"), rec.get_tag("ZS")) == ("unambig", "spliced_annot"):
                        deterministic.add(rec.get_tag("ZT"))

        won = set(stamped)
        assert won <= annotated | spans, f"unexpected winners: {sorted(won - annotated - spans)}"
        assert {"t_cover", "t_single"} <= won, (
            f"a single-exon transcript won nothing: {sorted(won)}"
        )
        assert won & spans, f"no fragment was won by a synthetic span: {sorted(won)}"
        assert deterministic & {"t_multi", "t_sibling"}, "the deterministic path stamped no winner"
        for t_id, values in stamped.items():
            expected = AF_NASCENT if t_id in spans else AF_ANNOTATED
            assert values == {expected}, (
                f"{t_id} won records stamped {sorted(hex(v) for v in values)}, not {expected:#x}"
            )


@pytestmark_scenario
class TestAnnotatedBamWriterRobustness:
    """What an aligner's or an annotation's ordinary output must not break in the annotated-BAM pass."""

    _DOCUMENTED_ZS = {
        "spliced_annot",
        "spliced_implicit",
        "unspliced",
        "unknown",
    }

    @staticmethod
    def _sim(scenario, n_fragments=300):
        from rigel.sim import ReadSimConfig

        return scenario.build(
            n_fragments=n_fragments,
            sim_config=ReadSimConfig(
                frag_mean=200,
                frag_std=30,
                frag_min=80,
                frag_max=450,
                read_length=100,
                strand_specificity=1.0,
                seed=42,
            ),
        )

    @staticmethod
    def _run(bam_path, index, annotated_bam, **kwargs):
        from rigel.config import BamScanConfig, EMConfig, PipelineConfig
        from rigel.pipeline import run_pipeline

        return run_pipeline(
            bam_path,
            index,
            config=PipelineConfig(
                em=EMConfig(seed=42),
                scan=BamScanConfig(sj_strand_tag="ts"),
                annotated_bam_path=annotated_bam,
            ),
            **kwargs,
        )

    @staticmethod
    def _rewrite(src, dst, edit):
        """Copy a BAM record by record, in order, through ``edit(record, seen_names)``."""
        import pysam

        seen = set()
        with pysam.AlignmentFile(str(src), "rb") as fin:
            with pysam.AlignmentFile(str(dst), "wb", header=fin.header) as fout:
                for r in fin.fetch(until_eof=True):
                    edit(r, seen)
                    seen.add(r.query_name)
                    fout.write(r)

    def test_a_gene_without_a_name_is_annotated_with_a_dot(self, scenario, tmp_path):
        """A GTF need not name its genes (Ensembl leaves an unnamed gene without ``gene_name``; NCBI never writes it),
        so the index holds NaN there. The writer takes strings, so it writes a dot rather than raising a TypeError
        after scan, calibration and EM."""
        import pysam

        result = self._sim(scenario)
        g_df = result.index.g_df
        g_df["g_name"] = g_df["g_name"].astype(object)
        g_df.loc[g_df["g_id"] == "g1", "g_name"] = np.nan
        out = tmp_path / "annotated.bam"
        self._run(result.bam_path, result.index, out)
        with pysam.AlignmentFile(str(out), "rb") as f:
            names = {
                r.get_tag("ZR")
                for r in f.fetch(until_eof=True)
                if r.has_tag("ZG") and r.get_tag("ZG") == "g1"
            }
        assert names == {"."}

    def test_a_read_name_whose_first_record_is_filtered_stays_one_run(self, scenario, tmp_path):
        """A filtered record (here unmapped) is written through as it is read. When it opens a new read name while
        the previous read name's records are still held, writing it first would split its own read name around the
        held group and break the collation."""
        import pysam

        result = self._sim(scenario)
        src = tmp_path / "unmapped_first.bam"

        def unmap_first_mate_of_every_other_name(r, seen):
            if r.query_name not in seen and hash(r.query_name) % 2 == 0:
                r.flag |= 0x4

        self._rewrite(result.bam_path, src, unmap_first_mate_of_every_other_name)
        out = tmp_path / "annotated.bam"
        self._run(src, result.index, out)
        with pysam.AlignmentFile(str(out), "rb") as f:
            names = [r.query_name for r in f.fetch(until_eof=True)]
        runs = sum(1 for i, name in enumerate(names) if i == 0 or name != names[i - 1])
        assert runs == len(set(names))

    def test_an_aligners_tag_of_another_type_is_replaced(self, scenario, tmp_path):
        """HISAT2 writes ``ZS:i`` (its second-best alignment score). Rigel's ``ZS`` is a string and htslib will not
        update a tag in place across types, so the writer replaces the tag rather than leaving HISAT2's integer."""
        import pysam

        result = self._sim(scenario)
        src = tmp_path / "zs_int.bam"
        self._rewrite(result.bam_path, src, lambda r, seen: r.set_tag("ZS", -12, value_type="i"))
        out = tmp_path / "annotated.bam"
        self._run(src, result.index, out)
        with pysam.AlignmentFile(str(out), "rb") as f:
            stamped = [r.get_tag("ZS") for r in f.fetch(until_eof=True) if r.has_tag("ZT")]
        assert stamped and set(stamped) <= self._DOCUMENTED_ZS

    def test_the_result_is_handed_over_before_the_annotated_bam_pass(self, scenario, tmp_path):
        """The CLI writes its tables in this hook, so a failure in the annotated-BAM pass cannot lose a
        finished run."""
        result = self._sim(scenario)
        out = tmp_path / "annotated.bam"
        seen = []
        self._run(
            result.bam_path,
            result.index,
            out,
            before_annotated_bam=lambda res: seen.append((out.exists(), res.estimator is not None)),
        )
        assert seen == [(False, True)] and out.exists()

    def test_the_cli_writes_its_tables_before_the_annotated_bam_pass(
        self, scenario, tmp_path, monkeypatch
    ):
        """The annotated-BAM pass re-reads the whole BAM after the quantification is done; if it fails, the finished
        tables must already be on disk rather than lost with it."""
        import rigel.annotate as annotate
        from rigel.cli import build_parser

        result = self._sim(scenario)

        def fail(*args, **kwargs):
            raise RuntimeError("the annotated-BAM pass failed")

        monkeypatch.setattr(annotate, "write_annotated_bam", fail)
        out = tmp_path / "out"
        args = build_parser().parse_args(
            [
                "quant",
                "--bam",
                str(result.bam_path),
                "--index",
                str(result.index_dir),
                "-o",
                str(out),
                "--annotated-bam",
                str(tmp_path / "annotated.bam"),
                "--sj-strand-tag",
                "ts",
            ]
        )
        with pytest.raises(RuntimeError, match="annotated-BAM pass"):
            args.func(args)
        assert (out / "quant.feather").exists() and (out / "summary.json").exists()


# ── the second pass reads the alignments the first did ───────────────────────────────────────────────────────────


def test_a_bam_replaced_between_the_passes_by_one_at_another_gene_is_refused(tmp_path):
    """The second pass re-reads the BAM; replaced by one whose pairs sit at gene B with every counter the scan kept
    unchanged, it must not tag B's alignments with A's transcript. The digest both passes keep reads each record's
    reference, position, flags and CIGAR, so the replacement is refused and its annotated BAM deleted."""
    from rigel.config import BamScanConfig, CalibrationConfig, EMConfig, PipelineConfig
    from rigel.pipeline import run_pipeline

    index = two_gene_index(tmp_path)
    reads, moved, tagged = tmp_path / "reads.bam", tmp_path / "moved.bam", tmp_path / "tagged.bam"
    three_pairs(reads, 0)
    three_pairs(moved, 1000)
    config = PipelineConfig(
        scan=BamScanConfig(total_threads=1),
        em=EMConfig(n_threads=1),
        calibration=CalibrationConfig(n_threads=1),
        annotated_bam_path=tagged,
    )
    with pytest.raises(RuntimeError, match="did not see what the scan saw"):
        run_pipeline(
            reads, index, config=config, before_annotated_bam=lambda _result: moved.replace(reads)
        )
    assert not tagged.exists()


def test_the_same_bam_read_twice_passes_the_cross_check(tmp_path):
    from rigel.config import BamScanConfig, CalibrationConfig, EMConfig, PipelineConfig
    from rigel.pipeline import run_pipeline

    index = two_gene_index(tmp_path)
    reads, tagged = tmp_path / "reads.bam", tmp_path / "tagged.bam"
    three_pairs(reads, 0)
    config = PipelineConfig(
        scan=BamScanConfig(total_threads=1),
        em=EMConfig(n_threads=1),
        calibration=CalibrationConfig(n_threads=1),
        annotated_bam_path=tagged,
    )
    run_pipeline(reads, index, config=config)
    assert tagged.exists()


def test_a_pass_built_with_other_settings_inside_a_run_leaves_the_run_alone(tmp_path):
    """The resolver's settings are each pass's own: a scanner built inside the run's pre-annotation callback, on the
    same loaded index with a 60-base fragment cap, changes nothing the run's own annotation pass reads. When the
    settings lived on the index's shared resolver, the inner scanner's cap reached the outer pass, which then refused
    pairs the scan had accepted."""
    from rigel.config import BamScanConfig, CalibrationConfig, EMConfig, PipelineConfig
    from rigel.pipeline import _native_scanner, run_pipeline

    index = two_gene_index(tmp_path)
    reads, tagged = tmp_path / "reads.bam", tmp_path / "tagged.bam"
    three_pairs(reads, 0)
    config = PipelineConfig(
        scan=BamScanConfig(total_threads=1),
        em=EMConfig(n_threads=1),
        calibration=CalibrationConfig(n_threads=1),
        annotated_bam_path=tagged,
    )
    run_pipeline(
        reads,
        index,
        config=config,
        before_annotated_bam=lambda _result: _native_scanner(
            index, BamScanConfig(max_frag_length=60)
        ),
    )
    assert tagged.exists()


def test_fill_locus_ids_handles_empty_transcript_index_and_masks_assigned():
    """``_fill_locus_ids`` must never eagerly gather on masked or empty transcript tables."""
    from rigel.annotate import _fill_locus_ids

    tbl = AnnotationTable.create(4)
    tbl.add_batch(
        frag_ids=np.array([0, 1, 2], dtype=np.int64),
        best_tids=np.array([-1, -1, -1], dtype=np.int32),
        best_gids=np.array([-1, -1, -1], dtype=np.int32),
        tx_flags=np.full(3, AF_GDNA_INTERGENIC, dtype=np.uint8),
        posteriors=np.ones(3, dtype=np.float32),
        frag_classes=np.full(3, -1, dtype=np.int8),
        n_candidates=np.zeros(3, dtype=np.int32),
    )
    _fill_locus_ids(tbl, np.zeros(0, dtype=np.int32))
    np.testing.assert_array_equal(tbl.locus_id[:3], [-1, -1, -1])

    tbl2 = AnnotationTable.create(4)
    tbl2.add_batch(
        frag_ids=np.array([0, 1, 2], dtype=np.int64),
        best_tids=np.array([1, 0, -1], dtype=np.int32),
        best_gids=np.array([0, 0, -1], dtype=np.int32),
        tx_flags=np.array([AF_ANNOTATED, AF_ANNOTATED, AF_GDNA_INTERGENIC], dtype=np.uint8),
        posteriors=np.ones(3, dtype=np.float32),
        frag_classes=np.zeros(3, dtype=np.int8),
        n_candidates=np.ones(3, dtype=np.int32),
        locus_ids=np.array([7, -1, -1], dtype=np.int32),
    )
    _fill_locus_ids(tbl2, np.array([3, 9], dtype=np.int32))
    np.testing.assert_array_equal(tbl2.locus_id[:3], [7, 3, -1])


def _shared_mate_index(tmp_path):
    """Two transcripts sharing [1000, 1200): T_spliced has intron [1200, 1400), T_unspliced spans [1000, 1350)."""
    from _index_builder import build_index

    gtf = (
        'chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id "g_spl"; transcript_id "T_spliced";\n'
        'chr1\tt\texon\t1401\t1600\t.\t+\t.\tgene_id "g_spl"; transcript_id "T_spliced";\n'
        'chr1\tt\texon\t1001\t1350\t.\t+\t.\tgene_id "g_unspl"; transcript_id "T_unspliced";\n'
    )
    idx_dir = tmp_path / "idx"
    idx_dir.mkdir()
    return build_index(idx_dir, gtf, {"chr1": 5000})


def _write_shared_mate_annotated(tmp_path, index, records, hit, winner_tid_name="T_unspliced"):
    """The one read pair's records as the writer stamps them, the pair placed at its usable hit number ``hit``: R1
    location by R1 location, each with its R2 locations, in record order."""
    import pysam
    from rigel.annotate import _tag_strings
    from rigel.buffer import FRAG_MULTIMAPPER
    from rigel.native import BamAnnotationWriter

    in_bam = tmp_path / "in.bam"
    header = {
        "HD": {"VN": "1.6", "SO": "queryname"},
        "SQ": [{"SN": "chr1", "LN": 5000}],
    }
    with pysam.AlignmentFile(str(in_bam), "wb", header=header) as f:
        for r in records:
            f.write(r)
    out_bam = tmp_path / "out.bam"
    row = index.t_df.loc[index.t_df["t_id"] == winner_tid_name].iloc[0]
    best_tid = int(row["t_index"])
    best_gid = int(row["g_index"])

    writer = BamAnnotationWriter(index.resolver, "auto", True, True, 1000)
    writer.write(
        str(in_bam),
        str(out_bam),
        np.array([0], dtype=np.int64),
        np.array([best_tid], dtype=np.int32),
        np.array([best_gid], dtype=np.int32),
        np.array([AF_ANNOTATED], dtype=np.uint8),
        np.array([0.9], dtype=np.float32),
        np.array([FRAG_MULTIMAPPER], dtype=np.int8),
        np.array([2], dtype=np.int32),
        np.array([0], dtype=np.int32),
        np.array([hit], dtype=np.int32),
        _tag_strings(index.t_df["t_id"].values),
        _tag_strings(index.g_df["g_id"].values),
        _tag_strings(index.g_df["g_name"].values),
    )
    with pysam.AlignmentFile(str(out_bam), "rb") as f:
        return list(f.fetch(until_eof=True))


def test_shared_mate_multimapper_two_physical_r1_copies_preserve_winner_tags_and_order(tmp_path):
    """A spliced nonwinner followed by an unspliced winner sharing R1 (two physical R1 records with
    reciprocal mate coordinates): each physical R1 is matched to its own partner so the losing pair
    carries ZH=(0, 0) / spliced_annot and the winning pair carries ZH=(1, 1) / unspliced, in exact
    input record order."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("frag0", R1_FWD, 1050, "50M", 1175, nh=2, nm=0),
        record("frag0", R2_REV, 1175, "25M200N25M", 1050, nh=2, nm=0, xs="+"),
        record("frag0", R1_FWD | SECONDARY, 1050, "50M", 1250, nh=2, nm=0),
        record("frag0", R2_REV | SECONDARY, 1250, "50M", 1050, nh=2, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=1)

    assert len(out) == 4
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (0, "spliced_annot", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
        (1, "unspliced", "multimapper"),
    ]


@pytest.mark.parametrize("winner_first", [False, True], ids=["loser_first", "winner_first"])
def test_shared_mate_multimapper_two_physical_r1_with_hi_both_orders(tmp_path, winner_first):
    """With distinct HI tags and reciprocal mate coordinates, both input orders stamp ZH=(0, 0) on
    the losing pair and ZH=(1, 1) on the winning pair."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    loser = [
        record(
            "frag0",
            R1_FWD | (SECONDARY if winner_first else 0),
            1050,
            "50M",
            1175,
            nh=2,
            hi=1,
            nm=0,
        ),
        record(
            "frag0",
            R2_REV | (SECONDARY if winner_first else 0),
            1175,
            "25M200N25M",
            1050,
            nh=2,
            hi=1,
            nm=0,
            xs="+",
        ),
    ]
    winner = [
        record(
            "frag0",
            R1_FWD | (0 if winner_first else SECONDARY),
            1050,
            "50M",
            1250,
            nh=2,
            hi=2,
            nm=0,
        ),
        record(
            "frag0",
            R2_REV | (0 if winner_first else SECONDARY),
            1250,
            "50M",
            1050,
            nh=2,
            hi=2,
            nm=0,
        ),
    ]
    records = winner + loser if winner_first else loser + winner
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=0 if winner_first else 1)

    assert len(out) == 4
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    expected_loser = [(0, "spliced_annot", "multimapper"), (0, "spliced_annot", "multimapper")]
    expected_winner = [(1, "unspliced", "multimapper"), (1, "unspliced", "multimapper")]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == (
        expected_winner + expected_loser if winner_first else expected_loser + expected_winner
    )


def test_shared_mate_multimapper_identical_mate_coords_disambiguated_by_hi(tmp_path):
    """When two R2 alignments share the exact same genomic start (different CIGARs) so both R1
    records carry identical mpos, HI tags disambiguate physical mate ownership. Without HI nothing
    does, and the primary R1 record is the marked one, whichever of the two is written first."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("frag0", R1_FWD, 1050, "50M", 1175, nh=2, hi=1, nm=0),
        record("frag0", R2_REV, 1175, "25M200N25M", 1050, nh=2, hi=1, nm=0, xs="+"),
        record("frag0", R1_FWD | SECONDARY, 1050, "50M", 1175, nh=2, hi=2, nm=0),
        record("frag0", R2_REV | SECONDARY, 1175, "50M", 1050, nh=2, hi=2, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=1)

    assert len(out) == 4
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (0, "spliced_annot", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
        (1, "unspliced", "multimapper"),
    ]

    for r in records:
        r.set_tag("HI", None)
    for ordered, hit in ((records, 1), (records[2:] + records[:2], 0)):
        out = _write_shared_mate_annotated(tmp_path, index, ordered, hit)
        marked = {(r.is_read1, r.is_secondary, r.get_tag("ZS")) for r in out if r.get_tag("ZH")}
        assert marked == {(True, False, "unspliced"), (False, True, "unspliced")}


def test_shared_mate_multimapper_single_physical_r1_gets_winner_tags(tmp_path):
    """When only one physical R1 record is shared by a spliced nonwinner and an unspliced winner,
    the single R1 record receives the winning hit's ZH=1/unspliced tags, exact input order is
    preserved, and exactly three output records are written."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("frag0", R1_FWD, 1050, "50M", 1175, nh=2, nm=0),
        record("frag0", R2_REV, 1175, "25M200N25M", 1050, nh=2, nm=0, xs="+"),
        record("frag0", R2_REV | SECONDARY, 1250, "50M", 1050, nh=2, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=1)

    assert len(out) == 3
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (1, "unspliced", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
    ]


def test_shared_mate_multimapper_extra_r1_alias_stays_used_and_unused_r2_is_marked(tmp_path):
    """Three physical R1 aliases with two usable hits and one rejected R2 (too long): each usable
    pair's mates match, the third R1 alias stays used but marks no second copy of the winning pair, the rejected
    R2 is marked unused_alignment, and exact input record order is preserved."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("frag0", R1_FWD, 1050, "50M", 1175, nh=3, nm=0),
        record("frag0", R2_REV, 1175, "25M200N25M", 1050, nh=3, nm=0, xs="+"),
        record("frag0", R1_FWD | SECONDARY, 1050, "50M", 1250, nh=3, nm=0),
        record("frag0", R2_REV | SECONDARY, 1250, "50M", 1050, nh=3, nm=0),
        record("frag0", R1_FWD | SECONDARY, 1050, "50M", 3500, nh=3, nm=0),
        record("frag0", R2_REV | SECONDARY, 3500, "50M", 1050, nh=3, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=1)

    assert len(out) == 6
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (0, "spliced_annot", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
        (1, "unspliced", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (0, "unknown", "unused_alignment"),
    ]


def test_shared_mate_multimapper_leftover_primary_rep_does_not_leak_unused(tmp_path):
    """When the primary R1 representative itself points to a rejected R2 while two secondary R1
    aliases match the two usable hits, the unclaimed primary R1 still resolves to a used stamp
    instead of leaking to unused_alignment."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("frag0", R1_FWD, 1050, "50M", 3500, nh=3, nm=0),
        record("frag0", R2_REV, 3500, "50M", 1050, nh=3, nm=0),
        record("frag0", R1_FWD | SECONDARY, 1050, "50M", 1175, nh=3, nm=0),
        record("frag0", R2_REV | SECONDARY, 1175, "25M200N25M", 1050, nh=3, nm=0, xs="+"),
        record("frag0", R1_FWD | SECONDARY, 1050, "50M", 1250, nh=3, nm=0),
        record("frag0", R2_REV | SECONDARY, 1250, "50M", 1050, nh=3, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=1)

    assert len(out) == 6
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (0, "spliced_annot", "multimapper"),
        (0, "unknown", "unused_alignment"),
        (0, "spliced_annot", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
        (1, "unspliced", "multimapper"),
    ]


@pytest.mark.parametrize("shift", [0, 1], ids=["same_r1", "shifted_r1"])
@pytest.mark.parametrize("winner_first", [False, True], ids=["loser_first", "winner_first"])
@pytest.mark.parametrize("with_hi", [True, False], ids=["with_hi", "without_hi"])
def test_physical_pairs_reserved_before_inferred_cross_combinations(
    tmp_path, shift, winner_first, with_hi
):
    """Observed physical pairs (reciprocal mate coordinates or matching HI) are reserved before
    inferred Cartesian cross-combinations: when R1@1050 and R1@1051 both pair with R2@1250
    (winning) and R2@1175 (losing), the inferred cross-combination (1050, 1250) must never steal
    R1@1050 from its observed physical pair (1050, 1175)."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    hi_loser = 1 if with_hi else None
    hi_winner = 2 if with_hi else None
    loser = [
        record(
            "pair",
            R1_FWD | (SECONDARY if winner_first else 0),
            1050,
            "50M",
            1175,
            nh=2,
            hi=hi_loser,
            nm=0,
        ),
        record(
            "pair",
            R2_REV | (SECONDARY if winner_first else 0),
            1175,
            "25M200N25M",
            1050,
            nh=2,
            hi=hi_loser,
            nm=0,
            xs="+",
        ),
    ]
    winner = [
        record(
            "pair",
            R1_FWD | (0 if winner_first else SECONDARY),
            1050 + shift,
            "50M",
            1250,
            nh=2,
            hi=hi_winner,
            nm=0,
        ),
        record(
            "pair",
            R2_REV | (0 if winner_first else SECONDARY),
            1250,
            "50M",
            1050 + shift,
            nh=2,
            hi=hi_winner,
            nm=0,
        ),
    ]
    records = winner + loser if winner_first else loser + winner
    hit = 0 if winner_first else 1 + 2 * shift
    out = _write_shared_mate_annotated(tmp_path, index, records, hit)

    assert len(out) == 4
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    expected_loser = [(0, "spliced_annot", "multimapper"), (0, "spliced_annot", "multimapper")]
    expected_winner = [(1, "unspliced", "multimapper"), (1, "unspliced", "multimapper")]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == (
        expected_winner + expected_loser if winner_first else expected_loser + expected_winner
    )


def test_extra_alias_on_winning_r2_does_not_upgrade_losing_physical_pair(tmp_path):
    """In a shifted-R1 multimapper with an extra alias at the winning R2 location (hi=3), the winning
    pair is marked once: neither that alias nor R1@1050 (hi=1) of the losing physical pair is."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("pair", R1_FWD, 1050, "50M", 1175, nh=3, hi=1, nm=0),
        record("pair", R2_REV, 1175, "25M200N25M", 1050, nh=3, hi=1, nm=0, xs="+"),
        record("pair", R1_FWD | SECONDARY, 1051, "50M", 1250, nh=3, hi=2, nm=0),
        record("pair", R2_REV | SECONDARY, 1250, "50M", 1051, nh=3, hi=2, nm=0),
        record("pair", R2_REV | SECONDARY, 1250, "50M", 1400, nh=3, hi=3, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=3)

    assert len(out) == 5
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (0, "spliced_annot", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
        (1, "unspliced", "multimapper"),
        (0, "unspliced", "multimapper"),
    ]


def test_shared_mate_multimapper_single_physical_r1_with_distinct_hi_upgrades(tmp_path):
    """When only one physical R1 record exists and carries HI=1 (matching the losing R2) while
    the winning R2 carries HI=2, winner precedence still upgrades the single shared R1 to ZH=1."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("frag0", R1_FWD, 1050, "50M", 1175, nh=2, hi=1, nm=0),
        record("frag0", R2_REV, 1175, "25M200N25M", 1050, nh=2, hi=1, nm=0, xs="+"),
        record("frag0", R2_REV | SECONDARY, 1250, "50M", 1050, nh=2, hi=2, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=1)

    assert len(out) == 3
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (1, "unspliced", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
    ]


@pytest.mark.parametrize("unpaired_mpos", [1051, 1400], ids=["points_to_winner_r1", "stray_mpos"])
def test_unpaired_winning_r2_does_not_clobber_losing_physical_pair(tmp_path, unpaired_mpos):
    """Two observed physical pairs (losing R1@1050/R2@1175 and winning R1@1051/R2@1250, no HI) and an
    extra R2@1260, which T_unspliced holds with either R1 as well: only the hit the pair is placed at is
    marked, never another that its transcript could explain."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("pair", R1_FWD, 1050, "50M", 1175, nh=3, nm=0),
        record("pair", R2_REV, 1175, "25M200N25M", 1050, nh=3, nm=0, xs="+"),
        record("pair", R1_FWD | SECONDARY, 1051, "50M", 1250, nh=3, nm=0),
        record("pair", R2_REV | SECONDARY, 1250, "50M", 1051, nh=3, nm=0),
        record("pair", R2_REV | SECONDARY, 1260, "50M", unpaired_mpos, nh=3, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=4)

    assert len(out) == 5
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (0, "spliced_annot", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
        (1, "unspliced", "multimapper"),
        (0, "unspliced", "multimapper"),
    ]


def test_one_way_mpos_physical_pairs_reserved_before_cross_combinations(tmp_path):
    """When R1 records point to their R2 partners (mpos=1175 / 1250) and R2 records carry no mpos
    (-1) and no HI, one-way mate pointers (score=2) still place every record with its partner,
    before the unbacked Cartesian cross-combinations (score=1)."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    records = [
        record("pair", R1_FWD, 1050, "50M", 1175, nh=2, nm=0),
        record("pair", R2_REV, 1175, "25M200N25M", -1, nh=2, nm=0, xs="+"),
        record("pair", R1_FWD | SECONDARY, 1051, "50M", 1250, nh=2, nm=0),
        record("pair", R2_REV | SECONDARY, 1250, "50M", -1, nh=2, nm=0),
    ]
    for r in (records[1], records[3]):
        r.next_reference_id = -1
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=3)

    assert len(out) == 4
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == [
        (0, "spliced_annot", "multimapper"),
        (0, "spliced_annot", "multimapper"),
        (1, "unspliced", "multimapper"),
        (1, "unspliced", "multimapper"),
    ]


@pytest.mark.parametrize("winner_first", [False, True], ids=["loser_first", "winner_first"])
def test_reserve_both_observed_pairs_at_the_same_geometry(tmp_path, winner_first):
    """Two distinct observed physical pairs at the same geometry (1050, 1175) with HI=1 and HI=3
    (both losing) plus one winning pair at (1051, 1250) with HI=2: every record of the losing pairs
    takes the splice type of its own pair, never that of the cross-combination (1050, 1250)."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    losing1 = [
        record(
            "pair",
            R1_FWD | (SECONDARY if winner_first else 0),
            1050,
            "50M",
            1175,
            nh=3,
            hi=1,
            nm=0,
        ),
        record(
            "pair",
            R2_REV | (SECONDARY if winner_first else 0),
            1175,
            "25M200N25M",
            1050,
            nh=3,
            hi=1,
            nm=0,
            xs="+",
        ),
    ]
    losing2 = [
        record("pair", R1_FWD | SECONDARY, 1050, "50M", 1175, nh=3, hi=3, nm=0),
        record(
            "pair",
            R2_REV | SECONDARY,
            1175,
            "25M200N25M",
            1050,
            nh=3,
            hi=3,
            nm=0,
            xs="+",
        ),
    ]
    winning = [
        record(
            "pair",
            R1_FWD | (0 if winner_first else SECONDARY),
            1051,
            "50M",
            1250,
            nh=3,
            hi=2,
            nm=0,
        ),
        record(
            "pair",
            R2_REV | (0 if winner_first else SECONDARY),
            1250,
            "50M",
            1051,
            nh=3,
            hi=2,
            nm=0,
        ),
    ]
    records = winning + losing1 + losing2 if winner_first else losing1 + winning + losing2
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=0 if winner_first else 3)

    assert len(out) == 6
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    exp_l = [(0, "spliced_annot", "multimapper"), (0, "spliced_annot", "multimapper")]
    exp_w = [(1, "unspliced", "multimapper"), (1, "unspliced", "multimapper")]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == (
        exp_w + exp_l + exp_l if winner_first else exp_l + exp_w + exp_l
    )


@pytest.mark.parametrize("winner_first", [False, True], ids=["loser_first", "winner_first"])
@pytest.mark.parametrize("n_pairs", [2, 256, 257])
def test_unique_complete_pairing_with_partial_hit_indices(tmp_path, winner_first, n_pairs):
    """When HI tags appear on only one mate of each pair (u0 HI=None / v0 HI=2 losing; u1 HI=1 /
    v1 HI=None winning) with identical mate coordinates, u0 matches v1 as well as v0. The winning
    pair is u1's and v1's, so u0 and v0 take the hit they write together, regardless of input order."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record

    index = _shared_mate_index(tmp_path)
    losing = [
        record(
            "pair",
            R1_FWD | (SECONDARY if winner_first else 0),
            1050,
            "25M1I24M",
            1175,
            nh=n_pairs,
            hi=None,
            nm=0,
        ),
        record(
            "pair",
            R2_REV | (SECONDARY if winner_first else 0),
            1175,
            "25M200N25M",
            1050,
            nh=n_pairs,
            hi=2,
            nm=0,
            xs="+",
        ),
    ]
    winning = [
        record(
            "pair",
            R1_FWD | (0 if winner_first else SECONDARY),
            1050,
            "50M",
            1175,
            nh=n_pairs,
            hi=1,
            nm=0,
        ),
        record(
            "pair",
            R2_REV | (0 if winner_first else SECONDARY),
            1175,
            "50M",
            1050,
            nh=n_pairs,
            hi=None,
            nm=0,
        ),
    ]
    records = winning + losing if winner_first else losing + winning
    # These additional pairs have known partners and cannot change the original four tags.
    for hi in range(3, n_pairs + 1):
        records.extend(
            [
                record("pair", R1_FWD | SECONDARY, 1080, "50M", 1250, nh=n_pairs, hi=hi, nm=0),
                record("pair", R2_REV | SECONDARY, 1250, "50M", 1080, nh=n_pairs, hi=hi, nm=0),
            ]
        )
    # R1 and R2 have a location each per pair, but the additional pairs share theirs
    hit = 0 if winner_first else min(n_pairs, 3) + 1
    out = _write_shared_mate_annotated(tmp_path, index, records, hit)

    assert len(out) == 2 * n_pairs
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    exp_l = [(0, "spliced_annot", "multimapper"), (0, "spliced_annot", "multimapper")]
    exp_w = [(1, "unspliced", "multimapper"), (1, "unspliced", "multimapper")]
    assert [(r.get_tag("ZH"), r.get_tag("ZS"), r.get_tag("ZC")) for r in out] == (
        (exp_w + exp_l if winner_first else exp_l + exp_w)
        + [(0, "unspliced", "multimapper")] * 2 * (n_pairs - 2)
    )


@pytest.mark.parametrize("with_hi", [True, False], ids=["with_hi_conflict", "reciprocal_only"])
def test_cross_pair_winning_transcript_marks_winning_mates_with_zh1(tmp_path, with_hi):
    """When two physical aligner pairs (r1_A, r2_A) and (r1_B, r2_B) are both non-winners (each
    carrying a transcript-specific splice junction) and the EM's winning transcript T_w is reachable
    only via the cross pair (r1_A, r2_B), the writer must still mark r1_A and r2_B with ZH=1 and the
    cross pair's ZS (``spliced_implicit``) while leaving r2_A and r1_B at ZH=0 and ``spliced_annot``."""
    from _bam_builder import R1_FWD, R2_REV, SECONDARY, record
    from _index_builder import build_index

    gtf = (
        'chr1\tt\texon\t1001\t1400\t.\t+\t.\tgene_id "g_a"; transcript_id "T_a";\n'
        'chr1\tt\texon\t1601\t1800\t.\t+\t.\tgene_id "g_a"; transcript_id "T_a";\n'
        'chr1\tt\texon\t1001\t1200\t.\t+\t.\tgene_id "g_b"; transcript_id "T_b";\n'
        'chr1\tt\texon\t1401\t1800\t.\t+\t.\tgene_id "g_b"; transcript_id "T_b";\n'
        'chr1\tt\texon\t1001\t1800\t.\t+\t.\tgene_id "g_w"; transcript_id "T_w";\n'
    )
    idx_dir = tmp_path / "idx_cross"
    idx_dir.mkdir()
    index = build_index(idx_dir, gtf, {"chr1": 5000})

    hi1 = 1 if with_hi else None
    hi2 = 2 if with_hi else None
    records = [
        record("pair", R1_FWD, 1050, "50M", 1375, nh=2, hi=hi1, nm=0),
        record("pair", R2_REV, 1375, "25M200N25M", 1050, nh=2, hi=hi1, nm=0, xs="+"),
        record("pair", R1_FWD | SECONDARY, 1175, "25M200N25M", 1650, nh=2, hi=hi2, nm=0, xs="+"),
        record("pair", R2_REV | SECONDARY, 1650, "50M", 1175, nh=2, hi=hi2, nm=0),
    ]
    out = _write_shared_mate_annotated(tmp_path, index, records, hit=1, winner_tid_name="T_w")

    assert len(out) == 4
    assert [(r.flag, r.reference_start) for r in out] == [
        (r.flag, r.reference_start) for r in records
    ]
    assert [(r.get_tag("ZH"), r.get_tag("ZS")) for r in out] == [
        (1, "spliced_implicit"),
        (0, "spliced_annot"),
        (0, "spliced_annot"),
        (1, "spliced_implicit"),
    ]
    assert all(r.get_tag("ZT") == "T_w" for r in out)
