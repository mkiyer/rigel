"""rigel.gtf — a streaming GTF/GFF2 parser.

Reads GENCODE-style GTF files, plain or gzipped, into ``GTFRecord`` dataclasses for ``rigel.index``'s build.
"""

import gzip
import logging
import math
import re
from collections.abc import Generator, Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

from .config import CONSTANTS

logger = logging.getLogger(__name__)


AttrValue = str | list[str]


@dataclass(slots=True)
class GTFWarnings:
    """Bound log volume per problem and per parse, without changing recovery."""

    problem: str
    count: int = 0

    def warn(self, message: str, *args) -> None:
        self.count += 1
        if self.count <= CONSTANTS.qc.report_examples:
            logger.warning(message, *args)

    def finish(self) -> None:
        omitted = self.count - CONSTANTS.qc.report_examples
        if omitted > 0:
            logger.warning(
                "GTF %s: %d total, %d additional warnings suppressed",
                self.problem,
                self.count,
                omitted,
            )


@dataclass(slots=True)
class GTFRecord:
    """One GTF line, its coordinates converted to 0-based half-open."""

    seqname: str
    source: str
    feature: str
    start: int
    end: int
    score: float | None
    strand: str
    phase: str
    attrs: dict[str, AttrValue] = field(default_factory=dict)
    tags: set[str] = field(default_factory=set)

    # `key "value";` or `key value;`, the last attribute's `;` optional, as many files omit it.
    # Group 1: key (no quotes, whitespace, semicolons, or `=`);
    # group 2: quoted value (supporting backslash-escaped quotes/backslashes);
    # group 3: unquoted single-token value (no whitespace, quotes, or semicolons).
    ATTR_TOKEN_PATTERN = re.compile(
        r'\s*([^";=\s]+)\s+(?:"((?:\\.|[^"\\])*)"|([^\s";]+))\s*(?:;|$)'
    )
    _UNESCAPE_QUOTED_PATTERN = re.compile(r'\\(["\\])')

    @classmethod
    def from_str(cls, s: str, *, recover: tuple[GTFWarnings, int] | None = None) -> "GTFRecord":
        """Parse one GTF line. Optional recovery applies only to nonessential exon attributes."""
        fields = s.rstrip("\r\n").split("\t")
        # Keep an empty ninth column. Extra tabs are harmless only after all nine fields.
        if len(fields) > 9 and all(not extra.strip() for extra in fields[9:]):
            fields = fields[:9]
        if len(fields) != 9:
            raise ValueError(f"Malformed GTF line, expected 9 columns: {s}")

        # GTF is 1-based inclusive; convert to 0-based half-open
        try:
            start_pos = int(fields[3]) - 1
            end_pos = int(fields[4])
        except ValueError:
            raise ValueError(f"Non-integer coordinates in line: {fields}")
        if start_pos < 0:
            raise ValueError(f"{fields[2]} has non-positive start coordinate ({fields[3]})")
        if end_pos <= start_pos:
            raise ValueError(f"{fields[2]} ends ({fields[4]}) before it starts ({fields[3]})")

        # score: '.' -> None
        score_val = None
        if fields[5] != ".":
            try:
                score_val = float(fields[5])
            except ValueError as exc:
                raise ValueError(f"Non-numeric score in line: {fields[5]}") from exc
            if not math.isfinite(score_val):
                raise ValueError(f"Non-finite score in line: {fields[5]}")

        # phase: 0, 1, 2 or '.'
        phase_val = fields[7]
        if phase_val != "." and phase_val not in {"0", "1", "2"}:
            raise ValueError(f"Invalid phase value: {phase_val}")

        parsed_attrs, parsed_tags = cls._parse_attrs(
            fields[8], recover=recover if fields[2] == "exon" else None
        )

        return cls(
            seqname=fields[0],
            source=fields[1],
            feature=fields[2],
            start=start_pos,
            end=end_pos,
            score=score_val,
            strand=fields[6],
            phase=phase_val,
            attrs=parsed_attrs,
            tags=parsed_tags,
        )

    def __str__(self) -> str:
        """The record as a GTF line, 1-based."""
        score_str = "." if self.score is None else str(self.score)

        def _escape(v: str) -> str:
            return v.replace("\\", "\\\\").replace('"', '\\"')

        attr_parts = []
        for k, v in self.attrs.items():
            if isinstance(v, list):
                for vv in v:
                    attr_parts.append(f'{k} "{_escape(vv)}";')
            else:
                attr_parts.append(f'{k} "{_escape(v)}";')
        for k in self.tags:
            attr_parts.append(f'tag "{_escape(k)}";')
        attr_field = " ".join(attr_parts)

        fields = [
            self.seqname,
            self.source,
            self.feature,
            str(self.start + 1),  # back to 1-based
            str(self.end),
            score_str,
            self.strand,
            self.phase,
            attr_field,
        ]
        return "\t".join(fields)

    @staticmethod
    def parse(
        line_iter: Iterable[str],
        *,
        parse_mode: Literal["strict", "warn-skip"] = "strict",
    ) -> Generator["GTFRecord", None, None]:
        """Parse GTF lines from an iterable, skipping blank and comment lines.

        Parameters
        ----------
        line_iter : Iterable[str]
            Input GTF lines.
        parse_mode : {"strict", "warn-skip"}
            - ``"strict"``: raise ``ValueError`` on malformed lines.
            - ``"warn-skip"``: warn on ignored optional exon attributes and skipped malformed lines.
        """
        if parse_mode not in {"strict", "warn-skip"}:
            raise ValueError(f"Invalid parse_mode {parse_mode!r}; expected 'strict' or 'warn-skip'")

        invalid = GTFWarnings("skipped lines")
        optional = GTFWarnings("exons with ignored attributes")
        for line_num, line in enumerate(line_iter, 1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            try:
                recover = (optional, line_num) if parse_mode == "warn-skip" else None
                record = GTFRecord.from_str(line, recover=recover)
            except ValueError as exc:
                if parse_mode == "strict":
                    raise ValueError(f"Malformed GTF at line {line_num}: {exc}") from exc
                invalid.warn("Skipping malformed GTF line %d: %s", line_num, exc)
                continue
            yield record
        invalid.finish()
        optional.finish()

    @classmethod
    def _parse_attrs(
        cls, raw_attr_field: str, *, recover: tuple[GTFWarnings, int] | None = None
    ) -> tuple[dict[str, AttrValue], set[str]]:
        """Parse the attribute column into attrs and tags; a repeated key (such as GENCODE's ``ont``) becomes a list."""
        attrs: dict[str, AttrValue] = {}
        tags: set[str] = set()

        text = raw_attr_field.strip()
        if not text or text == ".":
            return attrs, tags

        pos = 0
        end = len(text)
        ignored = []
        while pos < end:
            match = cls.ATTR_TOKEN_PATTERN.match(text, pos)
            if match is None:
                if recover is not None:
                    # Only skip a self-contained unquoted clause. A broken quote can hide
                    # semicolons, and a missing separator can hide an essential identifier.
                    start = pos
                    stop = text.find(";", start)
                    clause = text[start : stop if stop >= 0 else end].strip()
                    if not any(c in clause for c in '"\\=') and not {
                        "gene_id",
                        "transcript_id",
                    }.intersection(clause.split()):
                        ignored.append(clause)
                        pos = stop + 1 if stop >= 0 else end
                        continue
                raise ValueError(
                    f"Malformed GTF attributes at {text[pos:]!r} in column 9: {raw_attr_field!r}"
                )
            pos = match.end()
            key = match.group(1)
            if match.group(2) is not None:
                raw_val = match.group(2)
                value = (
                    cls._UNESCAPE_QUOTED_PATTERN.sub(r"\1", raw_val) if "\\" in raw_val else raw_val
                )
            else:
                value = match.group(3)

            if key == "tag":
                tags.add(value)
                continue

            if key in attrs:
                existing = attrs[key]
                if isinstance(existing, list):
                    existing.append(value)
                else:
                    attrs[key] = [existing, value]
            else:
                attrs[key] = value

        if ignored:
            for key in ("gene_id", "transcript_id"):
                identifier = attrs.get(key)
                if not isinstance(identifier, str) or not identifier.strip():
                    raise ValueError(f"Malformed GTF attributes without an unambiguous {key}")
            warnings, line = recover
            warnings.warn(
                "Ignoring malformed optional attribute(s) on GTF line %d: %r", line, ignored
            )
        return attrs, tags

    @staticmethod
    def parse_file(
        filepath: str | Path,
        *,
        parse_mode: Literal["strict", "warn-skip"] = "strict",
    ) -> Generator["GTFRecord", None, None]:
        """Parse a GTF file, plain or gzipped (``.gz``)."""
        filepath = Path(filepath)
        if not filepath.exists():
            raise FileNotFoundError(f"GTF file not found: {filepath}")

        open_func = gzip.open if filepath.suffix.lower() == ".gz" else open
        with open_func(filepath, "rt", encoding="utf-8") as f:
            yield from GTFRecord.parse(f, parse_mode=parse_mode)
