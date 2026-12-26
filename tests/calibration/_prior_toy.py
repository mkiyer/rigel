"""The prior-vs-oracle toy: the one contaminated three-gene scenario the ``LocusPriors`` tests and the message-layer
tests (``_transfer_harness.capture_sweep_inputs``) both build on, defined once. A ``_``-prefixed helper, so pytest
collects nothing here.
"""

from __future__ import annotations

from rigel.sim import GDNAConfig, ReadSimConfig, Scenario


def _scenario(name: str, seed: int, work_dir) -> Scenario:
    """Three genes, staggered isoforms, and one region shorter than the shortest fragment. The stagger feeds the
    ``boundary_spliced`` bank (a contiguous crossing by a molecule that spliced elsewhere can only land where a
    region_bound falls inside another transcript's exon), and the short region gives the toy empty objects.
    """
    sc = Scenario(name, genome_length=9000, seed=seed, work_dir=work_dir)
    sc.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(600, 1100), (1800, 2300)], "abundance": 60},
            {"t_id": "t1b", "exons": [(1000, 1100), (1800, 1900)], "abundance": 30},
        ],
    )
    sc.add_gene("g2", "-", [{"t_id": "t2", "exons": [(4000, 4500), (5200, 5700)], "abundance": 40}])
    sc.add_gene(
        "g3",
        "+",
        [
            {"t_id": "t3", "exons": [(6600, 7100), (7800, 8300)], "abundance": 25},
            {"t_id": "t3b", "exons": [(6600, 7100), (7400, 7440), (7800, 8300)], "abundance": 12},
        ],
    )
    return sc


_SIM = ReadSimConfig(
    frag_mean=180,
    frag_std=30,
    frag_min=80,
    frag_max=400,
    read_length=90,
    strand_specificity=0.99,
    seed=17,
)


def build_toy(tmp_path_factory):
    """Contaminated: gDNA at 1.0x the RNA fragment count, plus nascent RNA inside the introns."""
    sc = _scenario("pv", 17, tmp_path_factory.mktemp("pv_sim"))
    return sc.build_oracle(
        n_rna_fragments=4000,
        gdna_fraction=1.0,
        nascent_abundance=15.0,
        sim_config=_SIM,
        gdna_config=GDNAConfig(abundance=0.0, frag_mean=240, frag_std=45),
    )


def build_antisense_toy(tmp_path_factory):
    """The contaminated toy's library with one antisense gene laid over the first gene's exons, so that slots admit both
    strands and receive delivered rows: only there does the final solve integrate a tilt row, and ``build_toy`` has none.
    Two unspliced genes overlap the same way: nothing vouches for their RNA, so the refits read their overlap and the
    calibration solves it more than once."""
    sc = Scenario(
        "as", genome_length=9000, seed=17, work_dir=tmp_path_factory.mktemp("antisense_sim")
    )
    sc.add_gene(
        "g1",
        "+",
        [
            {"t_id": "t1", "exons": [(600, 1100), (1800, 2300)], "abundance": 60},
            {"t_id": "t1b", "exons": [(1000, 1100), (1800, 1900)], "abundance": 30},
        ],
    )
    sc.add_gene("g2", "-", [{"t_id": "t2", "exons": [(900, 1500), (2100, 2900)], "abundance": 40}])
    sc.add_gene("g3", "+", [{"t_id": "t3", "exons": [(6600, 7100), (7800, 8300)], "abundance": 25}])
    sc.add_gene("g4", "+", [{"t_id": "t4", "exons": [(3600, 4600)], "abundance": 30}])
    sc.add_gene("g5", "-", [{"t_id": "t5", "exons": [(4200, 5200)], "abundance": 30}])
    return sc.build_oracle(
        n_rna_fragments=4000,
        gdna_fraction=1.0,
        nascent_abundance=15.0,
        sim_config=_SIM,
        gdna_config=GDNAConfig(abundance=0.0, frag_mean=240, frag_std=45),
    )


def build_toy_zero_gdna(tmp_path_factory):
    """The zero-gDNA control: truth is exactly 0 at every locus, so a false positive has nothing to cancel against."""
    sc = _scenario("pv0", 23, tmp_path_factory.mktemp("pv0_sim"))
    return sc.build_oracle(
        n_rna_fragments=4000,
        gdna_fraction=0.0,
        nascent_abundance=15.0,
        sim_config=_SIM,
        gdna_config=GDNAConfig(abundance=0.0, frag_mean=240, frag_std=45),
    )
