"""Put simulated paired FASTQs in a reproducible order before trimming or quantification.

The simulator can emit runs of the same transcript or insert length. Estimators that
sample the beginning of a file then see a different library. Sort *pairs* by a keyed
hash of the unique template name. A prefix of that key picks the scratch bucket, so
changing the bucket count or the initial order cannot change the result.
"""

import argparse
import gzip
import hashlib
import json
import os
import tempfile
from contextlib import ExitStack, contextmanager
from pathlib import Path


def _record(stream):
    header = stream.readline()
    if not header:
        return None
    seq, plus, qual = stream.readline(), stream.readline(), stream.readline()
    if not qual.endswith(b"\n"):
        raise ValueError("truncated FASTQ record or missing final newline")
    name = header.split(maxsplit=1)[0] if header.startswith(b"@") else b""
    if len(name) < 2 or not plus.startswith(b"+"):
        raise ValueError("expected a named @ record and a + separator")
    length = len(seq.rstrip(b"\r\n"))
    if not length or length != len(qual.rstrip(b"\r\n")):
        raise ValueError("empty sequence or mismatched sequence and quality lengths")
    return name[1:], b"".join((header, seq, plus, qual))


def _pairs(left, right):
    while True:
        first, second = _record(left), _record(right)
        if first is None and second is None:
            return
        if first is None or second is None:
            raise ValueError("different numbers of mates")
        a, r1 = first
        b, r2 = second
        if a.endswith((b"/1", b"/2")) or b.endswith((b"/1", b"/2")):
            if not a.endswith(b"/1") or not b.endswith(b"/2"):
                raise ValueError("expected /1 and /2 mate suffixes")
            a, b = a[:-2], b[:-2]
        if not a or a != b:
            raise ValueError(f"mismatched template names {a!r} and {b!r}")
        yield a, r1, r2


@contextmanager
def _read(path):
    with (gzip.open if path.suffix == ".gz" else open)(path, "rb") as stream:
        yield stream


@contextmanager
def _write(path):
    with path.open("xb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", compresslevel=1, mtime=0) as gz:
            yield gz


class _Audit:
    def __init__(self):
        self.count = self.checksum = 0
        self.ordered = hashlib.sha256()

    def update(self, first, second):
        pair = first + second
        self.count += 1
        self.checksum += int.from_bytes(hashlib.sha256(pair).digest())
        self.ordered.update(pair)

    def fingerprint(self):
        return f"{self.checksum % (1 << 256):064x}"


def _masked(record, name, mate):
    """Remove comments and repeated names on separator lines. Preserve bases and qualities."""
    _, bases, _, quality = record.split(b"\n", 3)
    return b"@" + name + mate + b"\n" + bases + b"\n+\n" + quality


def shuffle(left, right, out, seed, buckets=64, *, mask_names=False):
    """Create a fresh directory. Validate the sorted, compressed records before publication."""
    if not 1 <= buckets <= 256 or not 0 <= seed < 2**64:
        raise ValueError("use 1..256 buckets and an unsigned 64-bit seed")
    if out.exists() or out.is_symlink():
        raise FileExistsError(out)
    key = seed.to_bytes(8)

    def rank(name):
        return hashlib.blake2b(name, key=key, digest_size=16).digest()

    def sort_key(name):
        # A masked name already encodes the rank in fixed-width order.
        return name if mask_names else rank(name)

    raw_input = hashlib.sha256() if mask_names else None
    before, after = _Audit(), _Audit()
    with tempfile.TemporaryDirectory(dir=out.parent) as stage:
        r1, r2 = Path(stage) / "R1.fastq.gz", Path(stage) / "R2.fastq.gz"
        with tempfile.TemporaryDirectory(dir=os.environ.get("TMPDIR") or stage) as scratch:
            paths = [Path(scratch) / str(i) for i in range(buckets)]
            with ExitStack() as stack, _read(left) as a, _read(right) as b:
                files = [stack.enter_context(p.open("xb")) for p in paths]
                for name, first, second in _pairs(a, b):
                    digest = rank(name)
                    if raw_input is not None:
                        raw_input.update(first)
                        raw_input.update(second)
                        label = b"p" + digest.hex().encode("ascii")
                        first = _masked(first, label, b"/1")
                        second = _masked(second, label, b"/2")
                    before.update(first, second)
                    files[digest[0] * buckets // 256].write(first + second)
            if not before.count:
                raise ValueError("empty library")
            with _write(r1) as a, _write(r2) as b:
                for path in paths:
                    with path.open("rb") as stream:
                        rows = sorted((sort_key(n), x, y) for n, x, y in _pairs(stream, stream))
                    for _, first, second in rows:
                        a.write(first)
                        b.write(second)
                    del rows
                    path.unlink()

        previous = b""
        with _read(r1) as a, _read(r2) as b:
            for name, first, second in _pairs(a, b):
                current = sort_key(name)
                if current <= previous:
                    raise ValueError("duplicate template, hash collision or incorrect output order")
                previous = current
                after.update(first, second)
        if before.count != after.count or before.fingerprint() != after.fingerprint():
            raise ValueError("pair count or contents changed during shuffle")
        result = {
            "order": "BLAKE2b-128(template, key=uint64be(seed))",
            "seed": seed,
            "buckets": buckets,
            "pairs": before.count,
            "pair_sha256_sum_mod_2^256": before.fingerprint(),
            "input_interleaved_sha256": before.ordered.hexdigest(),
            "output_interleaved_sha256": after.ordered.hexdigest(),
        }
        if raw_input is not None:
            result["mask_names"] = True
            result["masked_input_interleaved_sha256"] = before.ordered.hexdigest()
            result["input_interleaved_sha256"] = raw_input.hexdigest()
        # Prepare the marker beside the validated mates. Claim the output
        # directory exclusively, then expose the complete marker last.
        marker = Path(stage) / "manifest.json"
        marker.write_text(json.dumps(result, indent=2) + "\n")
        out.mkdir()
        for product in (r1, r2, marker):
            product.rename(out / product.name)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("r1", type=Path, help="unwrapped simulated FASTQ or FASTQ.gz")
    parser.add_argument("r2", type=Path)
    parser.add_argument("--out", type=Path, required=True, help="new directory under an existing parent")
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--buckets", type=int, default=64, help="1..256 scratch files (default 64)")
    parser.add_argument(
        "--mask-names", action="store_true",
        help="Replace simulated template names and comments with the pair's rank in hexadecimal",
    )
    args = parser.parse_args()
    try:
        result = shuffle(args.r1, args.r2, args.out, args.seed, args.buckets, mask_names=args.mask_names)
        print(json.dumps(result))
    except (ValueError, OSError, EOFError) as e:
        parser.error(str(e))


if __name__ == "__main__":
    main()
