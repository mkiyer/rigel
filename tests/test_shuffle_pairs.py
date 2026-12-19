"""Check the FASTQ permutation independently of the script's reader and spill format."""

import gzip
import hashlib
import json
from pathlib import Path

import pytest
import shuffle_pairs as pairs


def _record(i, mate):
    return f"@T{i}/{mate} description {i}\nGCA{mate}\n+T{i}/{mate}\nIII@\n".encode()


def _library(tmp_path, ids):
    a, b = tmp_path / "a.fq", tmp_path / "b.fq.gz"
    a.write_bytes(b"".join(_record(i, 1) for i in ids))
    b.write_bytes(gzip.compress(b"".join(_record(i, 2) for i in ids)))
    return a, b


def test_shuffle_independent_of_partition_and_initial_order(tmp_path, monkeypatch):
    scratch = tmp_path / "scratch"
    scratch.mkdir()
    monkeypatch.setenv("TMPDIR", str(scratch))
    ids = list(range(100))
    seed = 1927
    expected = sorted(
        ids,
        key=lambda i: hashlib.blake2b(
            f"T{i}".encode(), digest_size=16, key=seed.to_bytes(8, "big")
        ).digest(),
    )
    digests = []
    for buckets, order in ((1, ids), (7, ids[::-1]), (64, ids)):
        a, b = _library(tmp_path, order)
        out = tmp_path / f"shuffled-{buckets}"
        data = pairs.shuffle(a, b, out, seed, buckets)
        assert data == json.loads((out / "manifest.json").read_text())
        assert data["pairs"] == len(ids)
        for mate in (1, 2):
            raw = (out / f"R{mate}.fastq.gz").read_bytes()
            assert gzip.decompress(raw) == b"".join(_record(i, mate) for i in expected)
            assert raw == (tmp_path / "shuffled-1" / f"R{mate}.fastq.gz").read_bytes()
        for prefix, indices in (("input", order), ("output", expected)):
            content = b"".join(_record(i, m) for i in indices for m in (1, 2))
            assert data[f"{prefix}_interleaved_sha256"] == hashlib.sha256(content).hexdigest()
        digests.append(data["pair_sha256_sum_mod_2^256"])
    assert len(set(digests)) == 1
    assert not list(scratch.iterdir())
    other = pairs.shuffle(a, b, tmp_path / "other", seed + 1, 3)
    assert other["output_interleaved_sha256"] != data["output_interleaved_sha256"]


@pytest.mark.parametrize(
    "change,message",
    [
        (lambda x: b"", "different numbers"),
        (lambda x: x[:-1], "truncated"),
        (lambda x: x.replace(b"@T0", b"@other"), "mismatched template"),
        (lambda x: x.replace(b"/1", b"/2"), "suffixes"),
        (lambda x: x.replace(b"/1", b""), "suffixes"),
        (lambda x: x.replace(b"@T", b"T"), "named"),
        (lambda x: x.replace(b"+", b"-"), "separator"),
        (lambda x: x.replace(b"III", b"I"), "quality"),
    ],
)
def test_invalid_input_never_published(tmp_path, change, message):
    a, b = _library(tmp_path, range(3))
    a.write_bytes(change(a.read_bytes()))
    with pytest.raises(ValueError, match=message):
        pairs.shuffle(a, b, tmp_path / "out", 1, 3)
    assert set(tmp_path.iterdir()) == {a, b}


@pytest.mark.parametrize("ids,message", [([], "empty library"), ([1, 0, 1], "duplicate")])
def test_requires_nonempty_unique_templates(tmp_path, ids, message):
    a, b = _library(tmp_path, ids)
    with pytest.raises(ValueError, match=message):
        pairs.shuffle(a, b, tmp_path / "out", 0, 4)
    assert set(tmp_path.iterdir()) == {a, b}


def test_existing_directory_or_dangling_link_refused(tmp_path):
    a, b = _library(tmp_path, [0])
    dangling = tmp_path / "dangling"
    dangling.symlink_to(tmp_path / "absent")
    for out in (tmp_path, dangling, a):
        with pytest.raises(FileExistsError):
            pairs.shuffle(a, b, out, 0)
    assert dangling.is_symlink()
    assert a.read_bytes() == _record(0, 1)


@pytest.mark.parametrize("seed,buckets", [(-1, 2), (2**64, 1), (1, 0), (0, 257)])
def test_invalid_options(tmp_path, seed, buckets):
    with pytest.raises(ValueError, match="buckets"):
        pairs.shuffle(Path("unused"), Path("unused"), tmp_path / "out", seed, buckets)


def test_identical_unsuffixed_ids_and_readback_detects_changed_contents(tmp_path, monkeypatch):
    a, b = tmp_path / "a", tmp_path / "b"
    a.write_bytes(b"@A first\r\nACTG\r\n+\r\n+II@\r\n")
    b.write_bytes(b"@A second\nGCT\n+\n+I@\n")
    assert pairs.shuffle(a, b, tmp_path / "ok", 2**64 - 1, 1)["pairs"] == 1

    original = pairs._read

    def altered(path):
        if path.name == "R1.fastq.gz":
            path.write_bytes(gzip.compress(a.read_bytes().replace(b"ACTG", b"AGTG")))
        return original(path)

    monkeypatch.setattr(pairs, "_read", altered)
    with pytest.raises(ValueError, match="contents changed"):
        pairs.shuffle(a, b, tmp_path / "bad", 0, 1)
    assert not (tmp_path / "bad").exists()


def test_failed_manifest_write_cannot_publish_a_partial_pair(tmp_path, monkeypatch):
    a, b = _library(tmp_path, [1, 2])
    dest = tmp_path / "shuffled"

    def fail(path, data):
        path.write_bytes(data[:4].encode())
        raise OSError("out of space")

    monkeypatch.setattr(Path, "write_text", fail)
    with pytest.raises(OSError, match="out of space"):
        pairs.shuffle(a, b, dest, 4, 1)
    assert not dest.exists()
