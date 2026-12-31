"""Ownership and retry rules for interrupted quantification, including abrupt process exit."""

import os
import signal
import subprocess
import sys
from pathlib import Path

import pytest

from rigel import outputs


def _interrupt(root, target, death=signal.SIGKILL, *, annotated=False):
    """Terminate an independent writer inside its callback. No Python cleanup can run."""
    program = """
from pathlib import Path
import os, sys
from rigel import outputs

root, target = map(Path, sys.argv[1:3])
def write(tmp):
    tmp.write_bytes(b'unfinished')
    print(tmp, flush=True)
    os.kill(os.getpid(), int(sys.argv[3]))

options = {'annotated': target} if sys.argv[4] == 'yes' else {}
with outputs.exclusive_lock(root, **options):
    outputs.publish(target, write)
"""
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            program,
            root,
            target,
            str(int(death)),
            "yes" if annotated else "no",
        ],
        capture_output=True,
        text=True,
        timeout=45,
    )
    assert proc.returncode == -death, proc.stderr
    temp = Path(proc.stdout.strip().splitlines()[-1])
    assert temp.read_bytes() == b"unfinished"
    return temp


def test_index_publication_recovers_only_proven_temporary_files(tmp_path):
    """An uncatchable exit mid-table must not accumulate temporary siblings across retries."""
    from _index_builder import MINI_GTF, write_fasta

    from rigel.index import TranscriptIndex

    fasta = write_fasta(tmp_path / "genome.fa", {"chr1": 2000})
    gtf = tmp_path / "genes.gtf"
    gtf.write_text(MINI_GTF)
    root = tmp_path / "index"
    TranscriptIndex.build(fasta, gtf, root, write_tsv=False)
    foreign = root / ".ref_lengths.feather.abcdef123456.tmp"
    foreign.write_bytes(b"keep")

    program = """
import os, signal, sys
from pathlib import Path
import pandas as pd
from rigel.index import TranscriptIndex

def stop(self, path, **kwargs):
    Path(path).write_bytes(b"unfinished table")
    print(path, flush=True)
    os.kill(os.getpid(), signal.SIGKILL)

pd.DataFrame.to_feather = stop
TranscriptIndex.build(*sys.argv[1:], write_tsv=False)
"""
    child = subprocess.run(
        [sys.executable, "-c", program, fasta, gtf, root],
        capture_output=True,
        text=True,
        timeout=45,
    )
    assert child.returncode == -signal.SIGKILL, child.stderr
    interrupted = Path(child.stdout.strip().splitlines()[-1])
    assert interrupted.read_bytes() == b"unfinished table"
    assert not (root / "manifest.json").exists()

    # Temporarily repurposing the interrupted file as a source protects both names.
    interrupted.write_text(MINI_GTF)
    TranscriptIndex.build(fasta, interrupted, root, write_tsv=False)
    assert interrupted.read_text() == MINI_GTF

    # The CLI's YAML can be a symlink to one of the same two links.
    from rigel.cli import build_parser

    config = tmp_path / "build.yaml"
    config.symlink_to(interrupted)
    interrupted.write_text("no_tsv: true")
    args = build_parser().parse_args(
        [
            "index",
            "--fasta",
            str(fasta),
            "--gtf",
            str(gtf),
            "-o",
            str(root),
            "--no-mappability",
            "--config",
            str(config),
        ]
    )
    assert args.func(args) == 0
    assert config.read_text() == "no_tsv: true"

    TranscriptIndex.build(fasta, gtf, root, write_tsv=False)
    assert not interrupted.exists()
    assert not list(root.glob(".rigel-stage-*"))
    assert foreign.read_bytes() == b"keep"
    assert TranscriptIndex.load(root).num_transcripts == 5


def _begin(root, **kwargs):
    with outputs.exclusive_lock(root, **kwargs):
        outputs.begin_run(root)


@pytest.mark.parametrize("signum", [signal.SIGTERM, signal.SIGKILL])
def test_retry_recovers_only_its_own_interrupted_writes(tmp_path, signum):
    """An unrelated file with a plausible name and an ordinary hard link must both survive."""
    target = tmp_path / "quant.feather"
    old = tmp_path / ".quant.feather.abcdef123456.tmp"
    old.write_bytes(b"old")
    other = tmp_path / "unrelated"
    os.link(old, other)
    temp = _interrupt(tmp_path, target, signum)
    assert not target.exists()
    _begin(tmp_path)
    assert not temp.exists()
    assert set(tmp_path.iterdir()) == {old, other, tmp_path / outputs.LOCK}
    assert old.read_bytes() == other.read_bytes() == b"old"


@pytest.mark.parametrize("change", ["marker", "temp", "symlink", "third_link", "input", "new_lock"])
def test_an_unverifiable_pair_is_left_alone(tmp_path, change):
    temp = _interrupt(tmp_path, tmp_path / "quant.feather")
    (marker,) = tmp_path.glob(".rigel-stage-*")
    assert temp.samefile(marker)
    other = tmp_path / "other"
    other.write_bytes(b"other")
    protected = []
    if change == "marker":
        marker.unlink()
        marker.write_bytes(b"unrelated")
    elif change == "temp":
        temp.unlink()
        temp.write_bytes(b"reused")
    elif change == "symlink":
        temp.unlink()
        temp.symlink_to(other)
    elif change == "third_link":
        os.link(temp, tmp_path / "third")
    elif change == "input":
        alias = tmp_path / "input"
        alias.symlink_to(marker)
        protected = [alias]
    else:
        (tmp_path / outputs.LOCK).rename(tmp_path / "old-lock")
    before = {p: p.read_bytes() for p in tmp_path.iterdir()}
    _begin(tmp_path, inputs=protected)
    for path, content in before.items():
        assert path.read_bytes() == content


@pytest.mark.parametrize("external", [True, False])
def test_recovery_requires_the_same_annotation_target_and_writer(tmp_path, external):
    out = tmp_path / "out"
    out.mkdir()
    parent = tmp_path if external else out
    tagged = parent / "a.b[1]*.bam"
    tagged.write_bytes(b"prior complete annotation")
    temp = _interrupt(out, tagged, annotated=True)
    _begin(out)
    _begin(out, annotated=parent / "different.bam")
    other = tmp_path / "other"
    other.mkdir()
    _begin(other, annotated=tagged)
    assert temp.read_bytes() == b"unfinished"
    alias = tmp_path / "alias"
    alias.symlink_to(out, target_is_directory=True)
    _begin(alias, annotated=tagged)
    assert not temp.exists()
    assert not list(parent.glob(".rigel-stage-*"))
    assert tagged.read_bytes() == b"prior complete annotation"


def test_writes_without_hard_link_support_still_publish(tmp_path, monkeypatch):
    def reject(*args, **kwargs):
        raise PermissionError("no hard links")

    monkeypatch.setattr(outputs.os, "link", reject)
    with outputs.exclusive_lock(tmp_path):
        outputs.publish(tmp_path / outputs.SUMMARY, lambda p: p.write_text("complete"))
    assert {p.name for p in tmp_path.iterdir()} == {outputs.SUMMARY, outputs.LOCK}
    assert (tmp_path / outputs.SUMMARY).read_text() == "complete"


def test_failed_write_preserves_prior_bytes_and_releases_links(tmp_path):
    target = tmp_path / "quant.feather"
    target.write_bytes(b"prior")

    def fail(p):
        p.write_bytes(b"partial")
        raise ValueError("boom")

    with outputs.exclusive_lock(tmp_path), pytest.raises(ValueError, match="boom"):
        outputs.publish(target, fail)
    assert target.read_bytes() == b"prior"
    assert set(tmp_path.iterdir()) == {target, tmp_path / outputs.LOCK}


def test_retry_after_kill_during_real_quant_annotation(tmp_path):
    """The CLI keeps its writer context through the optional, potentially very large, BAM pass, and carries
    forward ownership of the genuine prior annotated BAM so a retry after SIGKILL still succeeds."""
    import json

    from _two_genes import three_pairs, two_gene_index

    from rigel import cli

    two_gene_index(tmp_path)
    bam = tmp_path / "A.bam"
    three_pairs(bam, 0)
    out = tmp_path / "run"
    tagged = tmp_path / "retained.bam"
    args = [
        "quant",
        "--bam",
        str(bam),
        "--index",
        str(tmp_path / "index"),
        "--threads",
        "1",
        "-o",
        str(out),
        "--annotated-bam",
        str(tagged),
    ]
    assert cli.quant_command(cli.build_parser().parse_args(args)) == 0
    prior = tagged.read_bytes()
    # the retry annotates other reads, so what it writes differs
    three_pairs(bam, 1000)
    program = """
import os, signal, sys
from pathlib import Path
from rigel import annotate, cli

def stop(writer, bam, output, *args, **kwargs):
    Path(output).write_bytes(b'unfinished')
    os.kill(os.getpid(), signal.SIGKILL)

annotate._annotate = stop
cli.quant_command(cli.build_parser().parse_args(sys.argv[1:]))
"""
    proc = subprocess.run(
        [sys.executable, "-c", program, *args], capture_output=True, text=True, timeout=90
    )
    assert proc.returncode == -signal.SIGKILL, proc.stderr
    assert tagged.read_bytes() == prior
    (temp,) = tmp_path.glob(".retained.bam.*.tmp")
    (marker,) = tmp_path.glob(".rigel-stage-*")
    assert temp.samefile(marker)
    interrupted = json.loads((out / outputs.SUMMARY).read_text())
    assert not interrupted["annotated_bam_published"]
    assert cli.quant_command(cli.build_parser().parse_args(args)) == 0
    finished = json.loads((out / outputs.SUMMARY).read_text())
    assert finished["annotated_bam_published"]
    assert tagged.read_bytes() != prior
    assert not temp.exists() and not marker.exists()
    assert not list(out.glob(".rigel-stage-*"))


@pytest.mark.parametrize("crash_point", ["during_tables", "after_record", "after_replace"])
def test_retry_preserves_annotated_bam_ownership_across_crash_windows(tmp_path, crash_point):
    """Ownership survives SIGKILL after summary retirement, between the new BAM's record and its publication, and
    immediately after the BAM is replaced, before the summary says so."""
    import json

    from _two_genes import three_pairs, two_gene_index

    from rigel import cli

    two_gene_index(tmp_path)
    bam = tmp_path / "A.bam"
    three_pairs(bam, 0)
    out = tmp_path / "run"
    tagged = tmp_path / "retained.bam"
    args = [
        "quant",
        "--bam",
        str(bam),
        "--index",
        str(tmp_path / "index"),
        "--threads",
        "1",
        "-o",
        str(out),
        "--annotated-bam",
        str(tagged),
    ]
    assert cli.quant_command(cli.build_parser().parse_args(args)) == 0
    prior = tagged.read_bytes()
    # the retry annotates other reads, so what it writes differs
    three_pairs(bam, 1000)

    if crash_point == "during_tables":
        program = """
import os, signal, sys
from rigel import cli, quant_writer

def stop(*args, **kwargs):
    os.kill(os.getpid(), signal.SIGKILL)

quant_writer._write_tables = stop
cli.quant_command(cli.build_parser().parse_args(sys.argv[1:]))
"""
    elif crash_point == "after_record":
        program = """
import os, signal, sys
from rigel import cli, outputs

real_record = outputs.record_annotated_bam

def stop(*args, **kwargs):
    real_record(*args, **kwargs)
    os.kill(os.getpid(), signal.SIGKILL)

outputs.record_annotated_bam = stop
cli.quant_command(cli.build_parser().parse_args(sys.argv[1:]))
"""
    else:
        program = """
import os, signal, sys
from rigel import cli, quant_writer

real_publish = quant_writer.publish_summary
calls = 0

def stop(summary_path, summary, *args, **kwargs):
    global calls
    calls += 1
    if summary.get("annotated_bam_published") is True:
        os.kill(os.getpid(), signal.SIGKILL)
    return real_publish(summary_path, summary, *args, **kwargs)

quant_writer.publish_summary = stop
cli.quant_command(cli.build_parser().parse_args(sys.argv[1:]))
"""

    proc = subprocess.run(
        [sys.executable, "-c", program, *args], capture_output=True, text=True, timeout=90
    )
    assert proc.returncode == -signal.SIGKILL, proc.stderr
    if crash_point == "during_tables":
        assert not (out / outputs.SUMMARY).exists()
        assert (out / outputs.PENDING).is_file()
        assert tagged.read_bytes() == prior
    else:
        mid = json.loads((out / outputs.SUMMARY).read_text())
        assert not mid["annotated_bam_published"]
        assert (tagged.read_bytes() == prior) is (crash_point == "after_record")

    assert cli.quant_command(cli.build_parser().parse_args(args)) == 0
    done = json.loads((out / outputs.SUMMARY).read_text())
    assert done["annotated_bam_published"]
    assert tagged.read_bytes() != prior
    assert not (out / outputs.PENDING).exists()


@pytest.mark.parametrize("crash_point", ["during_tables", "during_pass_2"])
def test_retry_after_move_and_kill_preserves_rebased_annotated_bam_ownership(tmp_path, crash_point):
    """The record names where the run directory was, so after a move of both, a SIGKILL during table publication or
    pass 2 does not strand the next retry."""
    import json
    import shutil

    from _two_genes import three_pairs, two_gene_index

    from rigel import cli

    before = tmp_path / "before"
    before.mkdir()
    two_gene_index(before)
    bam = before / "A.bam"
    three_pairs(bam, 0)
    tagged_before = before / "retained.bam"

    def make_args(root: Path) -> list[str]:
        return [
            "quant",
            "--bam",
            str(root / "A.bam"),
            "--index",
            str(root / "index"),
            "--threads",
            "1",
            "-o",
            str(root / "run"),
            "--annotated-bam",
            str(root / "retained.bam"),
        ]

    assert cli.quant_command(cli.build_parser().parse_args(make_args(before))) == 0
    prior = tagged_before.read_bytes()

    after = tmp_path / "after"
    shutil.move(str(before), str(after))
    args = make_args(after)
    out_after = after / "run"
    tagged_after = after / "retained.bam"
    # the retry annotates other reads, so what it writes differs
    three_pairs(after / "A.bam", 1000)

    if crash_point == "during_tables":
        program = """
import os, signal, sys
from rigel import cli, quant_writer

def stop(*args, **kwargs):
    os.kill(os.getpid(), signal.SIGKILL)

quant_writer._write_tables = stop
cli.quant_command(cli.build_parser().parse_args(sys.argv[1:]))
"""
    else:
        program = """
import os, signal, sys
from pathlib import Path
from rigel import annotate, cli

def stop(writer, bam, output, *args, **kwargs):
    Path(output).write_bytes(b'unfinished')
    os.kill(os.getpid(), signal.SIGKILL)

annotate._annotate = stop
cli.quant_command(cli.build_parser().parse_args(sys.argv[1:]))
"""

    proc = subprocess.run(
        [sys.executable, "-c", program, *args], capture_output=True, text=True, timeout=90
    )
    assert proc.returncode == -signal.SIGKILL, proc.stderr
    assert tagged_after.read_bytes() == prior

    assert cli.quant_command(cli.build_parser().parse_args(args)) == 0
    done = json.loads((out_after / outputs.SUMMARY).read_text())
    assert done["annotated_bam_published"]
    assert tagged_after.read_bytes() != prior
    assert not (out_after / outputs.PENDING).exists()


def test_two_writers_choosing_same_external_annotated_bam(tmp_path):
    """Two independent run directories choosing the same external ``--annotated-bam`` must never silently
    overwrite each other: an existing empty placeholder fails the contender before index load, and an absent
    target fails the slower writer atomically at publication."""
    import json
    from concurrent.futures import ThreadPoolExecutor
    from unittest.mock import patch

    from _two_genes import three_pairs, two_gene_index

    from rigel import annotate, cli
    from rigel.index import TranscriptIndex

    two_gene_index(tmp_path)
    bam_a, bam_b = tmp_path / "A.bam", tmp_path / "B.bam"
    three_pairs(bam_a, 0)
    three_pairs(bam_b, 1000)

    def quant_args(bam, out, ann):
        return [
            "quant",
            "--bam",
            str(bam),
            "--index",
            str(tmp_path / "index"),
            "--threads",
            "1",
            "-o",
            str(out),
            "--annotated-bam",
            str(ann),
        ]

    # Case 1: absent target — run A publishes while run B is running pass 2; run B refuses at publication.
    shared_absent = tmp_path / "shared_absent.bam"
    out_a, out_b = tmp_path / "run_a", tmp_path / "run_b"
    real_write = annotate.write_annotated_bam
    ran_a = False

    def race_before_b_publishes(*args, **kwargs):
        nonlocal ran_a
        if not ran_a:
            ran_a = True
            with patch.object(annotate, "write_annotated_bam", real_write):
                assert (
                    cli.quant_command(
                        cli.build_parser().parse_args(quant_args(bam_a, out_a, shared_absent))
                    )
                    == 0
                )
        return real_write(*args, **kwargs)

    with patch.object(annotate, "write_annotated_bam", side_effect=race_before_b_publishes):
        with pytest.raises(SystemExit, match="appeared|refusing to overwrite"):
            cli.quant_command(
                cli.build_parser().parse_args(quant_args(bam_b, out_b, shared_absent))
            )
    assert ran_a
    a_bytes = shared_absent.read_bytes()
    assert json.loads((out_a / outputs.SUMMARY).read_text())["annotated_bam_published"] is True
    assert json.loads((out_b / outputs.SUMMARY).read_text())["annotated_bam_published"] is False
    assert shared_absent.read_bytes() == a_bytes

    # Case 2: empty placeholder — run C holds the placeholder lock so run D fails before loading the index.
    shared_empty = tmp_path / "shared_empty.bam"
    shared_empty.touch()
    out_c, out_d = tmp_path / "run_c", tmp_path / "run_d"

    def contend_during_c(*args, **kwargs):
        with patch.object(
            TranscriptIndex, "load", side_effect=AssertionError("contender loaded index")
        ):
            with pytest.raises(SystemExit, match="locked"):
                pool.submit(
                    cli.quant_command,
                    cli.build_parser().parse_args(quant_args(bam_b, out_d, shared_empty)),
                ).result(timeout=5)
        return real_write(*args, **kwargs)

    with (
        ThreadPoolExecutor(max_workers=1) as pool,
        patch.object(annotate, "write_annotated_bam", side_effect=contend_during_c),
    ):
        assert (
            cli.quant_command(cli.build_parser().parse_args(quant_args(bam_a, out_c, shared_empty)))
            == 0
        )
    assert not out_d.exists()
    c_bytes = shared_empty.read_bytes()
    # After run C releases the lock, run D still refuses because run C owns shared_empty.bam.
    with patch.object(
        TranscriptIndex, "load", side_effect=AssertionError("contender loaded index")
    ):
        with pytest.raises(SystemExit, match="cannot be verified"):
            cli.quant_command(cli.build_parser().parse_args(quant_args(bam_b, out_d, shared_empty)))
    assert not out_d.exists()
    assert shared_empty.read_bytes() == c_bytes


def test_one_inaccessible_pair_does_not_block_recovery_of_the_rest(tmp_path, monkeypatch):
    files = [
        _interrupt(tmp_path, tmp_path / name) for name in ("quant.feather", "gene_quant.feather")
    ]
    markers = list(tmp_path.glob(".rigel-stage-*"))
    assert len(markers) == 2
    unlink = Path.unlink
    removed = []

    def fail_first(path, *args, **kwargs):
        if path in markers or path in files:
            removed.append(path)
            if len(removed) == 1:
                raise PermissionError("cannot remove marker")
        return unlink(path, *args, **kwargs)

    monkeypatch.setattr(Path, "unlink", fail_first)
    _begin(tmp_path)
    assert len(removed) == 3
    assert removed[0] in markers and removed[1] in markers and removed[2] in files
    assert removed[0].exists()
    assert not removed[1].exists() and not removed[2].exists()
    assert sum(path.exists() for path in files) == 1
    _begin(tmp_path)
    assert not any(path.exists() for path in files + markers)


def test_callback_replacing_temporary_refreshes_marker_and_leaves_no_orphans(tmp_path):
    """Callbacks that atomically replace the temporary sibling refresh the stage marker cleanly
    and leave no orphaned st_nlink==1 markers after normal publication or abrupt interruption."""
    target = tmp_path / "quant.feather"

    def replace_write(tmp: Path) -> None:
        other = tmp.with_name(tmp.name + ".swap")
        other.write_bytes(b"replaced-payload")
        os.replace(other, tmp)

    with outputs.exclusive_lock(tmp_path):
        outputs.publish(target, replace_write)
    assert target.read_bytes() == b"replaced-payload"
    assert not list(tmp_path.glob(".rigel-stage-*"))
    assert target.lstat().st_nlink == 1

    # SIGKILL right after the callback replaces temporary (before refresh) leaves an empty
    # st_nlink==1 placeholder marker that recovery cleans up cleanly.
    program = """
from pathlib import Path
import os, signal, sys
from rigel import outputs

root, target = map(Path, sys.argv[1:3])
def write(tmp):
    other = tmp.with_name(tmp.name + '.swap')
    other.write_bytes(b'replaced-unfinished')
    os.replace(other, tmp)
    os.kill(os.getpid(), signal.SIGKILL)

with outputs.exclusive_lock(root):
    outputs.publish(target, write)
"""
    proc = subprocess.run(
        [sys.executable, "-c", program, tmp_path, tmp_path / "gene_quant.feather"],
        capture_output=True,
        text=True,
        timeout=30,
    )
    assert proc.returncode == -signal.SIGKILL, proc.stderr
    assert len(list(tmp_path.glob(".rigel-stage-*"))) == 1
    _begin(tmp_path)
    assert not list(tmp_path.glob(".rigel-stage-*"))


def test_stage_marker_is_unlinked_after_os_replace(tmp_path, monkeypatch):
    """The hard-link stage marker must survive until after os.replace() exposes the product."""
    target = tmp_path / "quant.feather"
    real_replace = os.replace
    markers_at_replace: list[int] = []

    def observe_replace(src, dst):
        markers_at_replace.append(len(list(tmp_path.glob(".rigel-stage-*"))))
        return real_replace(src, dst)

    monkeypatch.setattr(os, "replace", observe_replace)
    with outputs.exclusive_lock(tmp_path):
        outputs.publish(target, lambda p: p.write_bytes(b"ok"))
    assert markers_at_replace == [1]
    assert not list(tmp_path.glob(".rigel-stage-*"))
    assert target.lstat().st_nlink == 1


@pytest.mark.parametrize("name", ["quant.feather", "annotated.bam"])
def test_retry_removes_the_marker_of_a_product_already_renamed(tmp_path, name):
    """Killed between the rename and the marker's removal, a writer leaves a second link to its finished product. The
    next run removes the link with the product, or the whole old file would stay on disk under the link's name. So it is
    with an annotated BAM, which the run must not otherwise touch before it has a new one."""
    target = tmp_path / name
    program = """
import os, signal, sys
from pathlib import Path
from rigel import outputs

real_replace = os.replace
def replace_and_die(src, dst):
    real_replace(src, dst)
    os.kill(os.getpid(), signal.SIGKILL)

os.replace = replace_and_die
target = Path(sys.argv[1])
with outputs.exclusive_lock(target.parent, annotated=target if target.suffix == ".bam" else None):
    outputs.publish(target, lambda path: path.write_bytes(b"finished"))
"""
    child = subprocess.run(
        [sys.executable, "-c", program, target], capture_output=True, text=True, timeout=45
    )
    assert child.returncode == -signal.SIGKILL, child.stderr
    (marker,) = tmp_path.glob(".rigel-stage-*")
    assert marker.samefile(target)
    unrelated = tmp_path / ".rigel-stage-unrelated"
    unrelated.write_bytes(b"keep")

    annotated = target if name.endswith(".bam") else None
    with outputs.exclusive_lock(tmp_path, annotated=annotated):
        outputs.begin_run(tmp_path)
        assert not marker.exists()
        assert annotated is None or target.read_bytes() == b"finished"
    assert unrelated.read_bytes() == b"keep"


def test_an_input_by_a_markers_name_is_kept(tmp_path):
    """Recovery removes a marker's second link to a finished product, but not an input of this run that is such a link by
    the user's own doing and goes by a marker's name."""
    product = tmp_path / "quant.feather"
    product.write_bytes(b"finished")
    link = tmp_path / ".rigel-stage-0"
    os.link(product, link)
    (tmp_path / outputs.LOCK).touch()
    for inputs in ([link], []):
        outputs._Writer(tmp_path, [product], inputs)._recover_published([link])
        assert link.exists() == bool(inputs)
    assert product.read_bytes() == b"finished"


def test_stage_marker_hash_is_independent_of_mount_prefix(tmp_path):
    """Hashing relative paths instead of str(self.root) allows recovery across container mount prefixes."""
    mount_a = tmp_path / "host_a" / "out"
    mount_b = tmp_path / "container_b" / "nested" / "out"
    mount_a.mkdir(parents=True)
    mount_b.mkdir(parents=True)
    lock_a = mount_a / outputs.LOCK
    lock_a.touch()
    # Hard-link the same lock inode into mount_b to emulate the same filesystem mounted at a different path.
    os.link(lock_a, mount_b / outputs.LOCK)
    temp_a = mount_a / ".quant.feather.abcdef012345.tmp"
    temp_a.write_bytes(b"data")
    temp_b = mount_b / ".quant.feather.abcdef012345.tmp"
    os.link(temp_a, temp_b)

    writer_a = outputs._Writer(mount_a, [mount_a / "quant.feather"], [])
    writer_b = outputs._Writer(mount_b, [mount_b / "quant.feather"], [])
    assert (
        writer_a.marker(temp_a, temp_a.lstat()).name == writer_b.marker(temp_b, temp_b.lstat()).name
    )
