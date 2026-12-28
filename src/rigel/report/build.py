"""The report pipeline in one function, :func:`build_report`: load the substrate (:mod:`.substrate`), build the
view model (:mod:`.model`) and the chart specs (:mod:`.specs`), and write one HTML file (:mod:`.html`).

The output directory must be a ``rigel quant`` run of this version's summary schema
(:func:`~.substrate.load_substrate` refuses any other). Without ``vl-convert-python`` every chart is omitted, with a
warning naming the extra to install.
"""

from __future__ import annotations

import logging
import os
from pathlib import Path

from .. import outputs
from .html import render_html, vega_bundle
from .model import build_view_model
from .specs import build_charts
from .substrate import SubstrateError, load_substrate

logger = logging.getLogger(__name__)


def _protected_run_paths(summary: dict) -> tuple[list[Path], Path | None]:
    """Input and output paths recorded in *summary* that a report destination must never overwrite."""
    protected: list[Path] = []
    command = summary.get("command") if isinstance(summary, dict) else None
    arguments = command.get("arguments") if isinstance(command, dict) else None
    index_dir: Path | None = None
    if isinstance(arguments, dict):
        for key in ("bam_file", "annotated_bam"):
            val = arguments.get(key)
            if isinstance(val, str) and val.strip():
                protected.append(Path(val))
        idx_val = arguments.get("index_dir")
        if isinstance(idx_val, str) and idx_val.strip():
            index_dir = Path(idx_val)
    if isinstance(command, dict):
        cfg_val = command.get("config_file")
        if isinstance(cfg_val, str) and cfg_val.strip():
            protected.append(Path(cfg_val))
    config = summary.get("configuration") if isinstance(summary, dict) else None
    if isinstance(config, dict):
        ann_val = config.get("annotated_bam_path")
        if isinstance(ann_val, str) and ann_val.strip():
            protected.append(Path(ann_val))
    return protected, index_dir


def _validate_report_destination(
    out_path: Path,
    raw_out: str,
    output_dir: Path,
    summary: dict | None = None,
    *,
    check_symlink: bool = True,
) -> None:
    """Refuse unsafe report destinations before creating directories or writing any file."""
    if (
        raw_out.endswith(os.sep)
        or (os.altsep and raw_out.endswith(os.altsep))
        or out_path.name in ("", ".", "..")
        or out_path.is_dir()
    ):
        raise SubstrateError(f"Report destination {out_path} is a directory; pass a file path.")
    if out_path.name.casefold() == outputs.PENDING or outputs.paths_collide(
        out_path, output_dir / outputs.PENDING
    ):
        raise SubstrateError(f"Report destination {out_path} names a reserved mode journal")
    if out_path.name.casefold() == outputs.LOCK or outputs.paths_collide(
        out_path, output_dir / outputs.LOCK
    ):
        raise SubstrateError(f"Report destination {out_path} names a reserved run lock")
    try:
        outputs.check_reserved_directory(output_dir, out_path.parent)
        outputs.check_foreign_product(output_dir, out_path)
    except outputs.OutputConflictError as exc:
        raise SubstrateError(f"Report destination {out_path}: {exc}") from exc
    for product in outputs.managed_paths(output_dir):
        if product.name != outputs.REPORT and outputs.paths_collide(out_path, product):
            raise SubstrateError(
                f"Report destination {out_path} is a quantification product; choose another path."
            )
    if summary is not None:
        out_dest = outputs.destination_path(out_path)
        out_resolved = out_path.resolve()
        protected_files, index_dir = _protected_run_paths(summary)
        if index_dir is not None:
            idx_resolved = index_dir.resolve()
            if out_dest.is_relative_to(idx_resolved) or out_resolved.is_relative_to(idx_resolved):
                raise SubstrateError(
                    f"Report destination {out_path} is inside index directory {index_dir}; choose another path."
                )
            if index_dir.is_dir():
                for entry in sorted(index_dir.rglob("*")):
                    if outputs.paths_collide(out_path, entry):
                        raise SubstrateError(
                            f"Report destination {out_path} is index file {entry}; choose another path."
                        )
        for protected in protected_files:
            if outputs.paths_collide(out_path, protected):
                raise SubstrateError(
                    f"Report destination {out_path} collides with run file {protected}; choose another path."
                )
    if check_symlink and out_path.is_symlink():
        raise SubstrateError(
            f"Report destination {out_path} is a symbolic link; pass a concrete file path."
        )


def build_report(
    output_dir: str | Path,
    out_path: str | Path | None = None,
    title: str | None = None,
) -> Path:
    """Build a self-contained HTML QC report from a ``rigel quant`` output directory.

    Parameters
    ----------
    output_dir
        A ``rigel quant`` ``--output-dir`` (must contain ``summary.json``).
    out_path
        Destination HTML path. Defaults to ``<output_dir>/report.html``.
    title
        Document title. Defaults to ``"Rigel QC · <sample>"``.

    Returns
    -------
    Path
        The written HTML file.
    """
    output_dir = Path(output_dir)
    raw_out = str(out_path) if out_path is not None else str(output_dir / outputs.REPORT)
    out_path = Path(raw_out)
    # mkdir(parents=True) creates even the components that ".." cancels.
    if ".." in out_path.parent.parts:
        out_path = outputs.destination_path(out_path)
    _validate_report_destination(out_path, raw_out, output_dir, check_symlink=False)
    if not output_dir.is_dir():
        raise SubstrateError(f"Not a directory: {output_dir}")

    try:
        with outputs.shared_lock(output_dir):
            sub = load_substrate(output_dir)
            _validate_report_destination(out_path, raw_out, output_dir, summary=sub.summary)

            model = build_view_model(sub)
            charts = build_charts(sub)

            if title is None:
                title = f"Rigel QC · {model['meta']['sample']}"

            if vega_bundle() is None:
                logger.warning(
                    "[report] vl-convert-python is not installed — every chart will be "
                    "omitted. Install with: pip install 'rigel-rnaseq[report]'"
                )

            html = render_html(model, charts, title)
            out_path.parent.mkdir(parents=True, exist_ok=True)
            mode = None
            if outputs.destination_path(out_path) == outputs.destination_path(
                output_dir / outputs.REPORT
            ):
                mode = outputs.saved_modes(sub.summary).get(outputs.REPORT)
            outputs.publish(
                out_path, lambda p: p.write_text(html, encoding="utf-8"), prior_mode=mode
            )
            size_kb = out_path.stat().st_size / 1024
    except (outputs.OutputLockError, OSError) as exc:
        raise SubstrateError(f"Could not write report {out_path}: {exc}") from exc
    logger.info("[report] wrote %s (%.0f KB)", out_path, size_kb)
    return out_path
