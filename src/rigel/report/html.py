"""Assemble the self-contained report HTML.

Inlines the CSS, the front-end script, the view-model payload and, when ``vl-convert-python`` is installed, the
Vega / Vega-Lite / Vega-Embed runtime, so the one ``.html`` renders offline with no CDN, server or Node.js.
"""

from __future__ import annotations

import json
import logging
from functools import lru_cache
from html import escape
from importlib.resources import files

_ASSETS = files("rigel.report") / "assets"

# ES6 snippet for vl_convert.javascript_bundle: bundles the three libraries and exposes them as globals for
# report.js.
_VEGA_EXPOSE = "window.vegaEmbed = vegaEmbed; window.vega = vega; window.vegaLite = vegaLite;"

# The logger on which vl_convert's bundler reports each pass of its tree shaker, as an error.
_TREE_SHAKER = logging.getLogger("swc_ecma_transforms_optimization.simplify.dce")


def read_asset(name: str) -> str:
    return (_ASSETS / name).read_text(encoding="utf-8")


@lru_cache(maxsize=1)
def vega_bundle() -> str | None:
    """Return the inlinable Vega runtime, or ``None`` if vl-convert is absent.

    The bundle is the same for every report and is the slowest step of a build, so it is built once per process. The
    bundler's own report of its passes is suppressed while it runs, and nothing else is.
    """
    try:
        import vl_convert as vlc
    except ImportError:
        return None
    level = _TREE_SHAKER.level
    _TREE_SHAKER.setLevel(logging.CRITICAL)
    try:
        return vlc.javascript_bundle(_VEGA_EXPOSE)
    finally:
        _TREE_SHAKER.setLevel(level)


def _json_for_script(obj) -> str:
    """JSON-encode for safe embedding inside an inline <script> element."""
    return (
        json.dumps(obj, allow_nan=False)
        .replace("<", "\\u003c")
        .replace(">", "\\u003e")
        .replace("&", "\\u0026")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


SECTIONS = """
<div class="topbar"><div class="topbar-in">
  <div class="wm"><span class="dot"></span><span class="star">RIGEL</span><span class="sub">Quality&nbsp;Control</span></div>
  <div class="spacer"></div>
  <span class="chip">v__VERSION__</span>
  <span class="chip">schema&nbsp;__SCHEMA__</span>
  <button class="tbtn" id="theme-toggle" type="button" title="Toggle light / dark">◐ theme</button>
</div></div>

<div class="layout">
  <nav class="rail">
    <a href="#hero" class="active"><span class="rn">◆</span>Overview</a>
    <a href="#s-align"><span class="rn">01</span>Alignment</a>
    <a href="#s-frag"><span class="rn">02</span>Fragments</a>
    <a href="#s-strand"><span class="rn">03</span>Strand model</a>
    <a href="#s-fl"><span class="rn">04</span>Fragment length</a>
    <a href="#s-quant"><span class="rn">05</span>Quantification</a>
    <a href="#s-enrich"><span class="rn">06</span>Enrichment</a>
    <a href="#s-density"><span class="rn">07</span>gDNA density</a>
    <a href="#s-genes"><span class="rn">08</span>Gene expression</a>
    <a href="#s-config"><span class="rn">✦</span>Run configuration</a>
  </nav>
  <main class="main">


    <section class="hero" id="hero">
      <h1 id="hero-title">Rigel QC report</h1>
      <div class="meta" id="hero-meta"></div>
      <div class="verdicts" id="verdicts"></div>
    </section>

    <section class="panel" id="s-align">
      <div class="ph"><span class="eyebrow">01</span><h2>Alignment statistics</h2><span class="desc">Every read pair from the BAM, by fate</span></div>
      <div class="pb">
        <div class="kpis" id="align-kpis"></div>
        <div class="grid2 wide-left">
          <div>
            <p class="cap">Read fate — every read pair, by outcome</p>
            <div class="stackbar" id="align-bar"></div>
            <div class="legend" id="align-legend"></div>
          </div>
          <div class="tw"><p class="cap">Counts (records vs read pairs)</p><table class="data" id="align-table"></table></div>
        </div>
      </div>
    </section>

    <section class="panel" id="s-frag">
      <div class="ph"><span class="eyebrow">02</span><h2>Fragment composition</h2><span class="desc">Overlapping partitions — separate bars, not one pie</span></div>
      <div class="pb">
        <div class="kpis" id="frag-kpis"></div>
        <div class="grid2">
          <div>
            <p class="cap">Genomic context</p>
            <div class="stackbar" id="ctx-bar"></div><div class="legend" id="ctx-legend"></div>
          </div>
          <div>
            <p class="cap">Splice junctions · by class</p>
            <div class="stackbar" id="sj-bar"></div><div class="legend" id="sj-legend"></div>
          </div>
        </div>
      </div>
    </section>

    <section class="panel" id="s-strand">
      <div class="ph"><span class="eyebrow">03</span><h2>Strand model</h2><span class="desc">Library protocol &amp; strand specificity</span></div>
      <div class="pb"><div class="grid2 wide-left">
        <div>
          <p class="cap">Strand specificity</p>
          <div id="gauge"></div>
          <div class="kpis" id="strand-kpis" style="margin-top:16px"></div>
        </div>
        <div>
          <p class="cap">Read orientation</p>
          <div id="orient"></div>
          <div class="note" id="strand-note" style="margin-top:16px"></div>
        </div>
      </div></div>
    </section>

    <section class="panel" id="s-fl">
      <div class="ph"><span class="eyebrow">04</span><h2>Fragment length distributions</h2><span class="desc">Vega-Lite · hover, zoom, export</span></div>
      <div class="pb">
        <div class="grid2 wide-left">
          <div>
            <p class="cap">gDNA vs RNA — density-normalized overlay</p>
            <div class="vega-chart" id="vega-overlay"></div>
          </div>
          <div class="tw"><p class="cap">Summary statistics</p><table class="data" id="fl-table"></table></div>
        </div>
        <p class="cap" style="margin-top:24px">Per-category histograms</p>
        <div class="tw"><div class="vega-chart" id="vega-small_multiples"></div></div>
      </div>
    </section>

    <section class="panel" id="s-quant">
      <div class="ph"><span class="eyebrow">05</span><h2>Quantification</h2><span class="desc">Annotated transcripts · nascent RNA · gDNA</span></div>
      <div class="pb">
        <div class="kpis" id="pool-kpis"></div>
        <div class="grid2 wide-left">
          <div>
            <p class="cap">Assigned fragment pools</p>
            <div class="stackbar" id="pool-bar" style="height:34px"></div>
            <div class="legend" id="pool-legend"></div>
            <div class="tw" style="margin-top:20px"><table class="data" id="pool-table"></table></div>
          </div>
          <div style="display:flex;align-items:center;justify-content:center"><div id="pool-donut"></div></div>
        </div>
        <div class="note" id="quant-note" style="margin-top:16px"></div>
      </div>
    </section>

    <section class="panel" id="s-enrich">
      <div class="ph"><span class="eyebrow">06</span><h2>Calibration · Enrichment</h2><span class="desc">The gDNA bulk level and capture saturation</span></div>
      <div class="pb">
        <div class="kpis" id="enrich-kpis"></div>
        <div class="note" id="capture-note"></div>
      </div>
    </section>

    <section class="panel" id="s-density">
      <div class="ph"><span class="eyebrow">07</span><h2>Calibration · gDNA density across the genome</h2><span class="desc">Per-reference gDNA levels</span></div>
      <div class="pb">
        <div class="kpis" id="density-kpis"></div>
        <p class="cap" id="genome-cap">gDNA density across the genome</p>
        <div class="tw"><div class="vega-chart" id="vega-genome"></div></div>
        <div class="note">Log density, independent y per reference (so a high-density reference such as
          chrM can't flatten the others). Every region's density is in
          <span class="num">calibration_track.bedgraph</span> (IGV / UCSC).</div>

        <p class="cap" style="margin-top:22px">All references · by gDNA count</p>
        <div class="search">
          <input id="rsearch" type="text" placeholder="reference…" aria-label="Search references"/>
          <span class="hint" id="rcount"></span>
        </div>
        <div class="tw"><table class="data" id="ref-table"></table></div>
        <div class="pager" id="ref-pager"></div>
      </div>
    </section>

    <section class="panel" id="s-genes">
      <div class="ph"><span class="eyebrow">08</span><h2>Gene expression</h2><span class="desc">Look up any gene</span></div>
      <div class="pb">
        <div class="search">
          <input id="gsearch" type="text" placeholder="gene name, ID, biotype…" aria-label="Search genes"/>
          <span class="hint" id="gcount"></span>
        </div>
        <div class="tw"><table class="data" id="gene-table"></table></div>
        <div class="pager" id="gene-pager"></div>
      </div>
    </section>

    <section class="panel" id="s-config">
      <div class="ph"><span class="eyebrow">✦</span><h2>Run configuration</h2><span class="desc">Exactly how this run was invoked</span></div>
      <div class="pb"><details class="cfg" open><summary>Resolved parameters <span class="tw-c">rigel quant</span></summary><div class="cfg-body" id="cfg-body"></div></details></div>
    </section>

    <div class="foot">Generated by <b>rigel report</b> · self-contained &amp; offline · built from the run’s <span class="num">summary.json</span> + companion tables.</div>
  </main>
</div>
"""


#: How every report begins, and the tag that holds its data. One is recognized by the two (:func:`~.build.build_report`).
HEAD = (
    "<!doctype html>\n"
    '<html lang="en"><head>\n'
    '<meta charset="utf-8">\n'
    '<meta name="viewport" content="width=device-width, initial-scale=1">\n'
)
DATA_TAG = '<script id="rigel-data" type="application/json">'


def render_html(model: dict, charts: dict, title: str) -> str:
    """Render the full self-contained HTML document string."""
    css = read_asset("report.css")
    js = read_asset("report.js")
    bundle = vega_bundle()
    meta = model.get("meta", {})

    payload = _json_for_script({"model": model, "charts": charts})
    # Token replace (not str.format) so literal { } in the section HTML/CSS/JS are safe.
    version = escape(str(meta.get("version") or "?"))
    schema = escape(
        f"report/{meta.get('schema_version')}" if meta.get("schema_version") else "report"
    )
    sections = SECTIONS.replace("__VERSION__", version).replace("__SCHEMA__", schema)

    vega_tag = f"<script>{bundle}</script>" if bundle else ""

    return (
        f"{HEAD}"
        f"<title>{escape(title)}</title>\n"
        f"<style>{css}</style>\n"
        "</head><body>\n"
        f"{sections}\n"
        f"{DATA_TAG}{payload}</script>\n"
        "<script>window.__RIGEL__ = JSON.parse(document.getElementById('rigel-data').textContent);</script>\n"
        f"{vega_tag}\n"
        f"<script>{js}</script>\n"
        "</body></html>\n"
    )
