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


def test_masking_removes_annotations_and_preserves_every_pair(tmp_path):
    seed = 248
    ids = range(29)
    keys = {
        i: hashlib.blake2b(
            f"T{i}".encode(), key=seed.to_bytes(8, "big"), digest_size=16
        ).hexdigest()
        for i in ids
    }
    expected = sorted(ids, key=keys.__getitem__)

    def masked(i, mate):
        return f"@p{keys[i]}/{mate}\nGCA{mate}\n+\nIII@\n".encode()

    for n, order in ((1, ids), (9, ids[::-1])):
        a, b = _library(tmp_path, order)
        out = tmp_path / f"out-{n}"
        meta = pairs.shuffle(a, b, out, seed, n, mask_names=True)
        assert meta == json.loads((out / "manifest.json").read_text())
        assert meta["mask_names"] is True
        assert meta["pairs"] == len(ids)
        for mate in (1, 2):
            path = out / f"R{mate}.fastq.gz"
            assert gzip.decompress(path.read_bytes()) == b"".join(masked(i, mate) for i in expected)
            assert path.read_bytes() == (tmp_path / "out-1" / path.name).read_bytes()
        for key, seq, formatter in [
            ("input", order, _record),
            ("masked_input", order, masked),
            ("output", expected, masked),
        ]:
            raw = b"".join(formatter(i, m) for i in seq for m in (1, 2))
            assert meta[f"{key}_interleaved_sha256"] == hashlib.sha256(raw).hexdigest()
        fingerprint = sum(
            int.from_bytes(hashlib.sha256(masked(i, 1) + masked(i, 2)).digest(), "big") for i in ids
        )
        assert meta["pair_sha256_sum_mod_2^256"] == f"{fingerprint % (1 << 256):064x}"


def test_mask_unsuffixed_names_and_comments_on_both_mates(tmp_path):
    a, b = tmp_path / "a", tmp_path / "b"
    a.write_bytes(b"@test secret RNA\r\nTGCC\r\n+test\r\nI@@I\r\n")
    b.write_bytes(b"@test other\nGCC\n+test other\nI@I\n")
    out = tmp_path / "out"
    pairs.shuffle(a, b, out, 3, mask_names=True)
    digest = (
        hashlib.blake2b(b"test", key=(3).to_bytes(8, "big"), digest_size=16).hexdigest().encode()
    )
    assert (
        gzip.decompress((out / "R1.fastq.gz").read_bytes())
        == b"@p" + digest + b"/1\nTGCC\r\n+\nI@@I\r\n"
    )
    assert (
        gzip.decompress((out / "R2.fastq.gz").read_bytes()) == b"@p" + digest + b"/2\nGCC\n+\nI@I\n"
    )


def test_masked_cli_checks_the_written_bases(tmp_path, monkeypatch, capsys):
    import sys

    a, b = _library(tmp_path, [1, 2])
    dest = tmp_path / "visible"
    args = ["shuffle_pairs", str(a), str(b), "--seed", "1", "--mask-names", "--out", str(dest)]
    monkeypatch.setattr(sys, "argv", args)
    pairs.main()
    assert json.loads(capsys.readouterr().out)["mask_names"] is True
    assert not gzip.decompress((dest / "R1.fastq.gz").read_bytes()).startswith(b"@T")
    original = pairs._read

    def damaged(path):
        if path.name == "R2.fastq.gz":
            data = gzip.decompress(path.read_bytes())
            path.write_bytes(gzip.compress(data.replace(b"GCA", b"TCA", 1)))
        return original(path)

    monkeypatch.setattr(pairs, "_read", damaged)
    dest = tmp_path / "damaged"
    args[-1] = str(dest)
    with pytest.raises(SystemExit, match="2"):
        pairs.main()
    assert "contents changed" in capsys.readouterr().err
    assert not dest.exists()


def test_mask_duplicate_names_still_refused(tmp_path):
    a, b = _library(tmp_path, [4, 0, 4])
    with pytest.raises(ValueError, match="duplicate"):
        pairs.shuffle(a, b, tmp_path / "out", 5, mask_names=True)
    assert not (tmp_path / "out").exists()
