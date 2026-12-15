"""Additional coverage of annotated BAM destination ownership."""

import pytest
from _two_genes import three_pairs, two_gene_index

from rigel import cli
from rigel.report.build import build_report
from rigel.report.substrate import SubstrateError


@pytest.fixture
def quant(tmp_path):
    two_gene_index(tmp_path)

    def invoke(run_name, annotation=None):
        bam = tmp_path / f"{run_name}.bam"
        three_pairs(bam, 0 if run_name == "A" else 1000)
        args = [
            "quant",
            "--index",
            tmp_path / "index",
            "--bam",
            bam,
            "--threads",
            1,
            "-o",
            tmp_path / run_name,
        ]
        if annotation is not None:
            args.extend(["--annotated-bam", annotation])
        return cli.quant_command(cli.build_parser().parse_args(list(map(str, args))))

    return invoke


def test_annotated_path_with_dotdot_still_refuses_leaf_symlink(tmp_path, quant):
    (tmp_path / "holder").mkdir()
    destination = tmp_path / "existing"
    destination.write_bytes(b"untouched")
    link = tmp_path / "link"
    link.symlink_to(destination)
    with pytest.raises(SystemExit, match="symbolic link"):
        quant("A", tmp_path / "holder" / ".." / "link")
    assert destination.read_bytes() == b"untouched"
    assert link.is_symlink()
    assert not (tmp_path / "A").exists()


@pytest.mark.parametrize("action", ["quant", "report"])
def test_protect_completed_foreign_annotation(tmp_path, quant, action):
    ann = tmp_path / "B" / "annotated.bam"
    assert quant("B", ann) == 0
    before = ann.read_bytes()
    if action == "quant":
        with pytest.raises(SystemExit, match="another run"):
            quant("A", ann)
    else:
        assert quant("A") == 0
        with pytest.raises(SubstrateError, match="another run"):
            build_report(tmp_path / "A", ann)
    assert ann.read_bytes() == before
