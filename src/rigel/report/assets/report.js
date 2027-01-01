"use strict";
/* Rigel QC report front-end. Consumes window.__RIGEL__ = {model, charts}.
   Native HTML/SVG for tiles, bars, gauge, tables; Vega-Lite (window.vegaEmbed,
   inlined at build time) for every chart in `charts`. */
(function () {
  const R = window.__RIGEL__ || {};
  const M = R.model || {};
  const CHARTS = R.charts || {};

  /* ---------- helpers ---------- */
  const grp = (n) => Math.round(n).toLocaleString("en-US");
  const si = (n) => n >= 1e6 ? (n / 1e6).toFixed(1) + "M" : n >= 1e3 ? (n / 1e3).toFixed(1) + "k" : String(Math.round(n));
  const pc = (x) => (x * 100).toFixed(1) + "%";
  const g4 = (x) => String(parseFloat(Number(x).toPrecision(4)));
  // Single place that formats a data value by its tag — Python emits raw numbers,
  // all presentation happens here (see model.py). Non-numbers pass through as-is.
  function fmtValue(v, fmt) {
    if (typeof v !== "number" || !isFinite(v)) return v == null ? "" : String(v);
    switch (fmt) {
      case "pct": return pc(v);       // fraction 0..1 -> "58.8%"
      case "count": return si(v);     // 1.2M / 1.2k
      case "int": return grp(v);
      case "float3": return v.toFixed(3);
      case "g4": return g4(v);         // 4 significant figures
      case "times": return (v >= 10 ? grp(v) : String(parseFloat(v.toFixed(1)))) + "×";  // a multiple: "1.4×", "852×"
      case "pm4": return "±" + v.toFixed(4);  // a half-width: "±0.0050"
      default: return String(v);
    }
  }
  const SVGNS = "http://www.w3.org/2000/svg";
  const $ = (id) => document.getElementById(id);
  // A string a user or an annotation chose (a sample, a path, a gene, a reference) is text: escaped before
  // it joins markup that innerHTML parses.
  const esc = (s) => s == null ? "" : String(s).replace(/[&<>"']/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" })[c]);
  // A note is text and values: each part escaped before joining markup.
  const noteHtml = (parts) => parts.map((p) => typeof p === "string" ? esc(p) : esc(fmtValue(p.v, p.fmt))).join("");
  function H(tag, cls, html) { const e = document.createElement(tag); if (cls) e.className = cls; if (html != null) e.innerHTML = html; return e; }
  function el(tag, attrs, kids) { const e = document.createElementNS(SVGNS, tag); for (const k in (attrs || {})) e.setAttribute(k, attrs[k]); (kids || []).forEach((c) => e.appendChild(c)); return e; }
  function txt(t) { const e = document.createElementNS(SVGNS, "tspan"); e.textContent = t; return e; }
  function svg(w, h) { return el("svg", { viewBox: `0 0 ${w} ${h}`, role: "img" }); }
  function slotColor(cls) { return cls === "fmuted" ? "var(--muted)" : `var(--s${String(cls).replace(/\D/g, "") || "1"})`; }

  /* ---------- components ---------- */
  function icon(name) {
    const m = {
      target: '<circle cx="8" cy="8" r="6.5" fill="none" stroke="currentColor" stroke-width="1.4"/><circle cx="8" cy="8" r="3" fill="none" stroke="currentColor" stroke-width="1.4"/><circle cx="8" cy="8" r="1" fill="currentColor"/>',
      arrow: '<path d="M2 8h9M8 4l4 4-4 4" fill="none" stroke="currentColor" stroke-width="1.5" stroke-linecap="round" stroke-linejoin="round"/>',
      warn: '<path d="M8 1.5l6.5 12H1.5z" fill="none" stroke="currentColor" stroke-width="1.4" stroke-linejoin="round"/><path d="M8 6v3.5" stroke="currentColor" stroke-width="1.4" stroke-linecap="round"/><circle cx="8" cy="11.6" r=".9" fill="currentColor"/>',
      check: '<path d="M2.5 8.5l3.5 3.5 7.5-8" fill="none" stroke="currentColor" stroke-width="1.6" stroke-linecap="round" stroke-linejoin="round"/>',
    };
    return `<svg class="ic" viewBox="0 0 16 16" style="color:var(--vc,var(--accent))">${m[name] || ""}</svg>`;
  }
  function kpis(node, items) {
    if (!node) return; node.innerHTML = "";
    (items || []).forEach((d) => {
      const k = H("div", "kpi");
      const l = H("div", "l"); l.textContent = d.l == null ? "" : String(d.l);
      const v = H("div", "v"); v.textContent = fmtValue(d.v, d.fmt);
      k.appendChild(l);
      k.appendChild(v);
      node.appendChild(k);
    });
  }
  function stackBar(node, items) {
    if (!node) return;
    node.innerHTML = "";
    const tot = (items || []).reduce((s, d) => s + d.value, 0);
    if (tot <= 0) {
      // Empty state — a full-width neutral track, not a row of 2px slivers.
      const seg = H("div", "seg"); seg.style.flex = "1"; seg.style.background = "var(--surface-3)";
      const l = H("div", "pct", "none detected"); l.style.color = "var(--muted)"; l.style.textShadow = "none";
      seg.appendChild(l); node.appendChild(seg); return;
    }
    items.forEach((d) => {
      const seg = H("div", "seg"); seg.style.flex = `${d.value} 0 0`;
      seg.style.background = slotColor(d.cls);
      const frac = d.value / tot;
      if (frac > 0.06) seg.appendChild(H("div", "pct", pc(frac)));
      seg.title = `${d.label}: ${grp(d.value)} (${pc(frac)})`;
      node.appendChild(seg);
    });
  }
  function legend(node, items, withCounts) {
    if (!node) return;
    node.innerHTML = "";
    items.forEach((d) => {
      const li = H("span", "li");
      const sw = H("span", "swatch"); sw.style.background = slotColor(d.cls);
      const lab = H("span"); lab.textContent = d.label == null ? "" : String(d.label);
      li.appendChild(sw); li.appendChild(lab);
      if (withCounts) li.appendChild(H("span", "num", ` ${grp(d.value)}`));
      node.appendChild(li);
    });
  }
  function gauge(node, val) {
    if (!node) return;
    const W = 300, Hh = 168, cx = 150, cy = 150, r = 118, s = svg(W, Hh);
    const a0 = Math.PI, pt = (a, rr) => [cx + rr * Math.cos(a), cy - rr * Math.sin(a)];
    const arc = (b, c, col, w) => {
      const large = Math.abs(b - c) > Math.PI ? 1 : 0, sweep = c < b ? 1 : 0;
      const [x0, y0] = pt(b, r), [x1, y1] = pt(c, r);
      return el("path", { d: `M ${x0} ${y0} A ${r} ${r} 0 ${large} ${sweep} ${x1} ${y1}`, fill: "none", stroke: col, "stroke-width": w, "stroke-linecap": "round" });
    };
    s.appendChild(arc(a0, 0, "var(--grid)", 16));
    for (let v = 0.5; v <= 1.001; v += 0.1) {
      const a = a0 - (v - 0.5) / 0.5 * Math.PI;
      const [x1, y1] = pt(a, r + 9), [x2, y2] = pt(a, r + 2);
      s.appendChild(el("line", { x1, y1, x2, y2, class: "ax" }));
      const [tx, ty] = pt(a, r + 20);
      s.appendChild(el("text", { class: "tk", x: tx, y: ty + 3, "text-anchor": "middle" }, [txt(v.toFixed(1))]));
    }
    const av = a0 - (Math.min(1, Math.max(0.5, val)) - 0.5) / 0.5 * Math.PI;
    s.appendChild(arc(a0, av, "var(--s1)", 16));
    const [dx, dy] = pt(av, r); s.appendChild(el("circle", { cx: dx, cy: dy, r: 6, fill: "var(--s1)", stroke: "var(--surface)", "stroke-width": 2 }));
    s.appendChild(el("text", { x: cx, y: cy - 26, "text-anchor": "middle", class: "dl", style: "font-size:34px" }, [txt(val.toFixed(3))]));
    s.appendChild(el("text", { x: cx, y: cy - 8, "text-anchor": "middle", class: "tklab" }, [txt("strand specificity")]));
    node.innerHTML = ""; node.appendChild(s);
  }
  function orient(node, read1sense) {
    if (!node) return;
    const W = 440, Hh = 116, y = 62, s = svg(W, Hh);
    s.appendChild(el("line", { x1: 30, y1: y, x2: 410, y2: y, class: "ax", "stroke-width": 2 }));
    s.appendChild(el("path", { d: `M 410 ${y} l -10 -5 l 0 10 z`, fill: "var(--baseline)" }));
    s.appendChild(el("text", { x: 30, y: y - 14, class: "tklab" }, [txt("transcript  5′ → 3′  (sense strand)")]));
    // Reads share a fixed [x1,x2] span; the arrowhead end encodes sense/antisense
    // so a leftward (antisense) arrow never runs off the canvas.
    const x1 = 120, x2 = 300, r1s = read1sense, r2s = !read1sense;
    readArrow(s, x1, x2, y - 34, "s1", `R1  ${r1s ? "sense →" : "← antisense"}`, r1s);
    readArrow(s, x1, x2, y + 24, "s2", `R2  ${r2s ? "sense →" : "← antisense"}`, r2s);
    node.innerHTML = ""; node.appendChild(s);
  }
  function readArrow(s, x1, x2, y, color, label, sense) {
    s.appendChild(el("line", { x1, y1: y, x2, y2: y, stroke: `var(--${color})`, "stroke-width": 3, "stroke-linecap": "round" }));
    const head = sense ? `M ${x2} ${y} l -9 -5 l 0 10 z` : `M ${x1} ${y} l 9 -5 l 0 10 z`;
    s.appendChild(el("path", { d: head, fill: `var(--${color})` }));
    s.appendChild(el("text", { x: x1, y: y - 9, class: "tklab", style: "font-family:var(--mono);font-size:11px" }, [txt(label)]));
  }
  function donut(node, items, centerFrac) {
    if (!node) return;
    const W = 210, Hh = 210, cx = 105, cy = 105, r = 88, rin = 52, s = svg(W, Hh);
    const fullRing = (fill) => el("path", {
      d: `M ${cx} ${cy - r} A ${r} ${r} 0 1 1 ${cx} ${cy + r} A ${r} ${r} 0 1 1 ${cx} ${cy - r} Z ` +
         `M ${cx} ${cy - rin} A ${rin} ${rin} 0 1 0 ${cx} ${cy + rin} A ${rin} ${rin} 0 1 0 ${cx} ${cy - rin} Z`,
      fill, "fill-rule": "evenodd", stroke: "var(--surface)", "stroke-width": 2,
    });
    const tot = (items || []).reduce((a, d) => a + d.value, 0);
    if (tot <= 0) {
      s.appendChild(fullRing("var(--surface-3)"));
    } else {
      let a = -Math.PI / 2;
      items.forEach((d) => {
        const frac = d.value / tot; if (frac <= 0) return;
        if (frac >= 1 - 1e-9) {
          s.appendChild(fullRing(slotColor(d.cls)));
          return;
        }
        const a2 = a + frac * 2 * Math.PI, large = frac > 0.5 ? 1 : 0;
        const x0 = cx + r * Math.cos(a), y0 = cy + r * Math.sin(a), x1 = cx + r * Math.cos(a2), y1 = cy + r * Math.sin(a2);
        const xi0 = cx + rin * Math.cos(a2), yi0 = cy + rin * Math.sin(a2), xi1 = cx + rin * Math.cos(a), yi1 = cy + rin * Math.sin(a);
        s.appendChild(el("path", { d: `M ${x0} ${y0} A ${r} ${r} 0 ${large} 1 ${x1} ${y1} L ${xi0} ${yi0} A ${rin} ${rin} 0 ${large} 0 ${xi1} ${yi1} Z`, fill: slotColor(d.cls), stroke: "var(--surface)", "stroke-width": 2 }));
        a = a2;
      });
    }
    s.appendChild(el("text", { x: cx, y: cy - 4, "text-anchor": "middle", class: "dl", style: "font-size:24px" }, [txt(pc(centerFrac))]));
    s.appendChild(el("text", { x: cx, y: cy + 15, "text-anchor": "middle", class: "tklab" }, [txt("RNA")]));
    node.innerHTML = ""; node.appendChild(s);
  }

  /* ---------- tables ---------- */
  function fillTable(node, head, rows) {
    if (!node) return;
    node.innerHTML = `<thead><tr>${head}</tr></thead>`;
    const tb = H("tbody"); rows.forEach((r) => tb.appendChild(r)); node.appendChild(tb);
  }
  function alignTable() {
    const rows = (M.alignment.table || []).map(([k, v, f]) => {
      const tr = H("tr");
      const td = H("td"); td.textContent = k == null ? "" : String(k); tr.appendChild(td);
      tr.appendChild(H("td", "n num", grp(v)));
      const c = H("td", "n barcell");
      c.innerHTML = `<div class="fill" style="width:${(f * 100).toFixed(0)}%"></div><span class="num">${pc(f)}</span>`;
      tr.appendChild(c); return tr;
    });
    fillTable($("align-table"), `<th>Metric</th><th class="n">Reads</th><th class="n">%</th>`, rows);
  }
  function flTable() {
    const rows = (M.fl.table || []).map((r) => {  // [category, N, mean, sd, median, mode, overflow %, label]
      const tr = H("tr");
      const color = r[0] === "rna" ? "var(--s1)" : r[0] === "gdna" ? "var(--s8)" : "var(--ink)";
      tr.appendChild(H("td", null, `<span class="num" style="color:${color}">${esc(r[7])}</span>`));
      tr.appendChild(H("td", "n num", si(r[1])));
      [r[2], r[3], r[4], r[5]].forEach((v) => tr.appendChild(H("td", "n num", esc(v))));
      tr.appendChild(H("td", "n num", esc(r[6]) + "%"));
      return tr;
    });
    fillTable($("fl-table"), `<th>Category</th><th class="n">N</th><th class="n">mean</th><th class="n">sd</th><th class="n">med</th><th class="n">mode</th><th class="n">ovf</th>`, rows);
  }
  function poolTable() {
    const rows = (M.quant.table || []).map(([k, v, f, d]) => {
      const tr = H("tr");
      tr.appendChild(H("td", null, `<b>${esc(k)}</b>`));
      tr.appendChild(H("td", "n num", grp(v)));
      tr.appendChild(H("td", "n num", pc(f)));
      tr.appendChild(H("td", null, `<span style="color:var(--ink-2);font-size:12px">${esc(d)}</span>`));
      return tr;
    });
    fillTable($("pool-table"), `<th>Pool</th><th class="n">Fragments</th><th class="n">Share</th><th>Origin</th>`, rows);
  }
  // Reusable paginated + sortable + searchable table. Renders only the current
  // page, so a 20k-row table never floods the DOM. Zero dependency, CSP-safe.
  // cfg: {table, search, count, pager, noun, rows, columns, sort, dir, pageSize, hint}
  // Each column: {idx (row-array index), label, num?, search?, render(value,row)}.
  function dataTable(cfg) {
    const table = $(cfg.table); if (!table) return;
    const cols = cfg.columns;
    const searchIdx = cols.filter((c) => c.search).map((c) => c.idx);
    const st = { q: "", sort: cfg.sort ?? null, dir: cfg.dir ?? -1, page: 0, size: cfg.pageSize || 25 };

    function view() {
      let rows = cfg.rows;
      const q = st.q.toLowerCase();
      if (q) rows = rows.filter((r) => searchIdx.some((i) => String(r[i]).toLowerCase().includes(q)));
      if (st.sort != null) {
        const c = cols[st.sort], d = st.dir;
        rows = rows.slice().sort((a, b) => {
          if (!c.num) return String(a[c.idx]).localeCompare(String(b[c.idx])) * d;
          const na = a[c.idx], nb = b[c.idx];
          if (na == null && nb == null) return 0;
          if (na == null) return 1;
          if (nb == null) return -1;
          return (Number(na) - Number(nb)) * d;
        });
      }
      return rows;
    }

    function pager(total, pages) {
      const node = $(cfg.pager); if (!node) return;
      node.innerHTML = "";
      const sel = H("select");
      [10, 25, 50, 100].forEach((n) => {
        const o = document.createElement("option");
        o.value = n; o.textContent = n + " / page"; if (n === st.size) o.selected = true;
        sel.appendChild(o);
      });
      sel.onchange = () => { st.size = +sel.value; st.page = 0; render(); };
      const prev = H("button", "pg-btn", "‹ prev"); prev.disabled = st.page <= 0;
      prev.onclick = () => { st.page--; render(); };
      const next = H("button", "pg-btn", "next ›"); next.disabled = st.page >= pages - 1;
      next.onclick = () => { st.page++; render(); };
      node.appendChild(sel); node.appendChild(prev); node.appendChild(next);
      node.appendChild(H("span", "pg-info", `page ${grp(st.page + 1)} of ${grp(pages)}`));
    }

    function render() {
      const rows = view();
      const total = rows.length;
      const pages = Math.max(1, Math.ceil(total / st.size));
      st.page = Math.min(Math.max(st.page, 0), pages - 1);
      const page = rows.slice(st.page * st.size, st.page * st.size + st.size);
      const head = cols.map((c, i) => {
        const arrow = st.sort === i ? (st.dir < 0 ? " ▾" : " ▴") : "";
        return `<th class="sortable${c.num ? " n" : ""}" data-c="${i}">${c.label}${arrow}</th>`;
      }).join("");
      table.innerHTML = `<thead><tr>${head}</tr></thead>`;
      const tb = H("tbody");
      for (const r of page) {
        const tr = H("tr");
        cols.forEach((c) => tr.appendChild(H("td", c.num ? "n num" : null, c.render(r[c.idx], r))));
        tb.appendChild(tr);
      }
      table.appendChild(tb);
      table.querySelectorAll("th.sortable").forEach((h) => {
        h.onclick = () => {
          const i = +h.dataset.c;
          if (st.sort === i) st.dir = -st.dir; else { st.sort = i; st.dir = cols[i].num ? -1 : 1; }
          st.page = 0; render();
        };
      });
      const c = $(cfg.count);
      if (c) c.textContent = `${grp(total)} ${cfg.noun || "rows"}${st.q ? " (filtered)" : ""}` +
        (cfg.hint ? cfg.hint() : "");
      pager(total, pages);
    }

    const s = $(cfg.search);
    if (s) s.addEventListener("input", (e) => { st.q = e.target.value; st.page = 0; render(); });
    render();
  }

  function geneTable() {
    const g = M.genes || { rows: [] };  // rows: [gene_name, gene_id, gene_type, ref, strand, tpm, count, effective_length, n_transcripts[, tpm_cond]]
    const columns = [
      { idx: 0, label: "Gene", search: true, render: (v) => `<b>${esc(v)}</b>` },
      { idx: 1, label: "ID", search: true, render: (v) => `<span class="num" style="color:var(--muted);font-size:11.5px">${esc(v)}</span>` },
      { idx: 2, label: "type", search: true, render: (v) => `<span style="font-size:11px;color:var(--ink-2)">${esc(v)}</span>` },
      { idx: 3, label: "locus", render: (v, r) => `<span class="num" style="font-size:11.5px">${esc(r[3])} ${esc(r[4])}</span>` },
      { idx: 5, label: "TPM", num: true, render: (v) => Number(v).toLocaleString("en-US") },
      { idx: 6, label: "count", num: true, render: (v) => grp(v) },
      { idx: 7, label: "eff. length", num: true, render: (v) => Number(v).toLocaleString("en-US") },
      { idx: 8, label: "n_tx", num: true, render: (v) => String(v) },
    ];
    if (g.has_tpm_cond) {
      columns.splice(5, 0, {
        idx: 9,
        label: "TPM (cond)",
        num: true,
        render: (v) => v == null ? "—" : Number(v).toLocaleString("en-US"),
      });
    }
    dataTable({
      table: "gene-table", search: "gsearch", count: "gcount", pager: "gene-pager",
      noun: "expressed genes", rows: g.rows || [], sort: 4, dir: -1,
      hint: () => (g.truncated ? ` · showing top ${grp(g.shown)} of ${grp(g.total)} by TPM (full set in gene_quant.feather)` : ""),
      columns,
    });
  }
  function config() {
    const b = $("cfg-body"); if (!b) return; b.innerHTML = "";
    const cfg = M.config || {};
    for (const g in cfg) {
      b.appendChild(H("div", "cfg-group", esc(g)));
      for (const k in cfg[g]) {
        const r = H("div", "cfg-row");
        r.appendChild(H("span", "kk", esc(k)));
        r.appendChild(H("span", "vv", esc(cfg[g][k])));
        b.appendChild(r);
      }
    }
  }

  /* ---------- hero / verdicts ---------- */
  function hero() {
    const m = M.meta || {};
    if ($("hero-title")) $("hero-title").textContent = m.sample || "Rigel QC report";
    const meta = $("hero-meta");
    if (meta) {
      const bits = [];
      if (m.sample) bits.push(`Sample <b>${esc(m.sample)}</b>`);
      if (m.created) bits.push(`Generated <b>${esc(m.created)}</b>`);
      if (m.version) bits.push(`Rigel <b>${esc(m.version)}</b>`);
      if (m.index) {
        const idxName = m.index.replace(/[\\/]+$/, "").split(/[\\/]/).pop() || m.index;
        bits.push(`Index <b>${esc(idxName)}</b>`);
      }
      meta.innerHTML = bits.join("");
    }
    const v = $("verdicts"); if (v) {
      v.innerHTML = "";
      (M.verdicts || []).forEach((d) => {
        const t = H("div", `vt s-${esc(d.s)}`);
        t.innerHTML = `<div class="k">${icon(d.icon)}${esc(d.k)}</div><div class="v">${esc(fmtValue(d.v, d.fmt))}</div><div class="n">${noteHtml(d.n)}</div>`;
        v.appendChild(t);
      });
    }
  }

  /* ---------- Vega-Lite theming ---------- */
  function curTheme() {
    const a = document.documentElement.getAttribute("data-theme");
    if (a === "dark" || a === "light") return a;
    return window.matchMedia && matchMedia("(prefers-color-scheme: dark)").matches ? "dark" : "light";
  }
  // Single source of palette truth: read the live CSS custom properties so Vega
  // charts always match report.css (and the active theme) — no duplicated hexes.
  function cssVar(name, fallback) {
    const v = getComputedStyle(document.documentElement).getPropertyValue(name).trim();
    return v || fallback;
  }
  function themeConfig() {
    const cat = [1, 2, 3, 4, 5, 6, 7, 8].map((i) => cssVar("--s" + i, "#888888"));
    const ink = cssVar("--ink", "#000"), ink2 = cssVar("--ink-2", "#444");
    const muted = cssVar("--muted", "#888"), grid = cssVar("--grid", "#ddd");
    const baseline = cssVar("--baseline", "#ccc");
    const font = "system-ui,-apple-system,'Segoe UI',Roboto,sans-serif";
    return {
      background: "transparent", font,
      view: { stroke: null },
      range: { category: cat },
      mark: { color: cat[0] },
      axis: { labelColor: muted, titleColor: ink2, gridColor: grid, domainColor: baseline, tickColor: baseline, labelFont: font, titleFont: font, gridOpacity: 0.7, labelFontSize: 10, titleFontSize: 11 },
      legend: { labelColor: ink2, titleColor: ink2, labelFont: font, titleFont: font },
      header: { labelColor: ink2, titleColor: ink2, labelFont: font, titleFont: font },
      title: { color: ink, font },
    };
  }
  function embedAll() {
    const hasVega = typeof window.vegaEmbed === "function";
    // ast: Vega's expressions run in the interpreter that vega-embed holds, with no eval or new Function, so the charts
    // draw under a strict Content-Security-Policy (shared Artifacts, VS Code webviews, notebooks) as in a local file.
    const opts = { config: themeConfig(), renderer: "svg", actions: { export: true, source: true, compiled: false, editor: false }, ast: true };
    // Every .vega-chart container is named vega-<key>; embed CHARTS[key] or show why not.
    document.querySelectorAll(".vega-chart").forEach((node) => {
      const key = node.id.replace(/^vega-/, "");
      node.innerHTML = "";
      if (!hasVega) {
        node.innerHTML = `<div class="chart-note">Vega runtime not embedded — install <span class="num">rigel[report]</span> to render this chart.</div>`;
        return;
      }
      const spec = CHARTS[key];
      if (!spec) { node.innerHTML = `<div class="chart-note">No data for this chart in the run.</div>`; return; }
      window.vegaEmbed(node, spec, opts).catch((e) => {
        node.innerHTML = "";
        const err = H("div", "chart-note");
        err.textContent = `chart error: ${e}`;
        node.appendChild(err);
      });
    });
  }
  function initCharts() {
    embedAll();
    // Re-embed on theme change (host toggle stamps data-theme; OS pref may change)
    new MutationObserver(embedAll).observe(document.documentElement, { attributes: true, attributeFilter: ["data-theme"] });
    if (window.matchMedia) {
      const mq = matchMedia("(prefers-color-scheme: dark)");
      (mq.addEventListener ? mq.addEventListener.bind(mq, "change") : mq.addListener.bind(mq))(embedAll);
    }
  }

  /* ---------- theme toggle (standalone file: no host toggle) ---------- */
  function initThemeToggle() {
    const btn = $("theme-toggle"); if (!btn) return;
    btn.addEventListener("click", () => {
      const next = curTheme() === "dark" ? "light" : "dark";
      document.documentElement.setAttribute("data-theme", next);
    });
  }

  /* ---------- short-RNA TPM note (Section 05) ---------- */
  function quantNote() {
    const n = $("quant-note"); if (!n) return;
    const s = M.quant && M.quant.short_rna;
    if (!s) { n.style.display = "none"; return; }
    n.style.display = "";
    const condBit = s.tpm_cond_share == null
      ? ""
      : ` (the same transcripts hold <span class="num">${esc(fmtValue(s.tpm_cond_share, "pct"))}</span> of <span class="num">tpm_cond</span>)`;
    const condNote = s.tpm_cond_share == null
      ? ""
      : `<span class="num">tpm</span> divides by the effective length, an average over all of the library's fragments, in which those too long for a short RNA count as nothing. ` +
        `<span class="num">tpm_cond</span> divides by the length given that a fragment fits, as Salmon and kallisto do: a few fragments weigh less there, ` +
        `but where short RNA was broken up as the long RNA was it reads too low. Neither is right for every library. Within a sample, compare mRNAs over the protein-coding transcripts alone; `;
    n.innerHTML = `<b>Transcripts with an effective length ≤ <span class="num">${esc(fmtValue(s.cutoff_bp, "g4"))}</span> bp:</b> ` +
      `<span class="num">${esc(fmtValue(s.n_transcripts, "int"))}</span> expressed transcript(s) hold ` +
      `<span class="num">${esc(fmtValue(s.tpm_share, "pct"))}</span> of annotated TPM${condBit} from ` +
      `<span class="num">${esc(fmtValue(s.count_share, "pct"))}</span> of annotated fragments ` +
      `(<span class="num">${esc(fmtValue(s.count, "int"))}</span> fragments). ` +
      `Because TPM sums to 1,000,000 across annotated transcripts, a few fragments on these transcripts can compress all other transcripts' TPMs. ` +
      condNote +
      `${condNote ? "between" : "Between"} samples, use <span class="num">count</span> with library-size scaling (e.g. DESeq2 / edgeR).`;
  }

  /* ---------- capture note: calibration's own result ---------- */
  function captureNote() {
    const n = $("capture-note"); if (!n) return;
    const c = M.calibration.capture;
    const bulkPhrase = c.bulk_density == null
      ? "no intergenic bulk density was available"
      : `intergenic bulk density <span class="num">${esc(fmtValue(c.bulk_density, "g4"))}</span> gDNA fragments/bp`;
    const raisedPhrase = c.exons_raised == null
      ? ""
      : `chance exons are raised <span class="num">${esc(fmtValue(c.exons_raised, "pct"))}</span>; `;
    const heading = c.detection === "Seen on the exons"
      ? "Capture seen on the exons"
      : c.detection === "Seen in the RNA alone"
        ? "Capture seen in the RNA alone"
        : "Capture not seen";
    if (c.weight <= 0) {
      n.innerHTML = `<b>No capture was read</b> (${bulkPhrase}), so every capture efficiency ` +
        `is 1 and every <span class="num">em_effective_length</span> (internal EM diagnostic) equals ` +
        `<span class="num">effective_length</span>. Reported <span class="num">tpm</span> always uses ` +
        `straight <span class="num">effective_length</span>. In a captured library with little gDNA the capture may not show.`;
    } else {
      n.innerHTML = `<b>${esc(heading)}</b> (${raisedPhrase}` +
        `<span class="num">${esc(fmtValue(c.chance, "pct"))}</span> of gDNA's correction for capture applied): ` +
        `each gDNA efficiency is raised to that power, and RNA gets a part of the result. The applied enrichment ` +
        `saturates at <span class="num">${esc(fmtValue(c.saturation, "g4"))}×</span> the uncaptured baseline for gDNA ` +
        `(${bulkPhrase}) and at <span class="num">${esc(fmtValue(c.rna_saturation, "g4"))}×</span> for RNA, scaling ` +
        `<span class="num">em_effective_length</span> (an internal EM diagnostic only; reported <span class="num">tpm</span> ` +
        `uses straight <span class="num">effective_length</span>, and cross-sample comparisons should use ` +
        `<span class="num">count</span> or straight <span class="num">tpm</span>). A low value is no proof against capture: ` +
        `with little gDNA the capture may not show.`;
    }
  }

  /* ---------- reference table (all references, by gDNA count) ---------- */
  function refTable() {
    const cal = M.calibration || {};
    const rt = cal.ref_table || [];  // [ref, n_regions, count_gdna, gdna/bp, fraction_gdna]
    const cap = $("genome-cap");
    // the genome track's reference cap is the view model's, never restated here
    const nonzeroRefs = rt.filter((r) => r[2] > 0).length;
    if (cap) cap.textContent = `gDNA density across the genome — top ${Math.min(cal.genome_track_refs, nonzeroRefs)} of ${grp(rt.length)} references by gDNA count`;
    dataTable({
      table: "ref-table", search: "rsearch", count: "rcount", pager: "ref-pager",
      noun: "references", rows: rt, sort: 2, dir: -1,
      columns: [
        { idx: 0, label: "Reference", search: true, render: (v) => `<span class="num">${esc(v)}</span>` },
        { idx: 1, label: "regions", num: true, render: (v) => grp(v) },
        { idx: 2, label: "gDNA count", num: true, render: (v) => si(v) },
        { idx: 3, label: "gDNA/bp", num: true, render: (v) => Number(v).toExponential(2) },
        { idx: 4, label: "gDNA fraction", num: true, render: (v) => pc(v) },
      ],
    });
  }

  /* ---------- scroll spy ---------- */
  function spy() {
    const links = [...document.querySelectorAll(".rail a")];
    const map = links.map((a) => ({ a, el: document.querySelector(a.getAttribute("href")) })).filter((x) => x.el);
    const obs = new IntersectionObserver((ents) => {
      ents.forEach((e) => { if (e.isIntersecting) { links.forEach((l) => l.classList.remove("active")); const m = map.find((x) => x.el === e.target); if (m) m.a.classList.add("active"); } });
    }, { rootMargin: "-30% 0px -60% 0px" });
    map.forEach((x) => obs.observe(x.el));
  }

  /* ---------- boot ---------- */
  function boot() {
    hero();
    kpis($("align-kpis"), M.alignment.kpis); stackBar($("align-bar"), M.alignment.fate); legend($("align-legend"), M.alignment.fate, true); alignTable();
    kpis($("frag-kpis"), M.fragments.kpis);
    stackBar($("ctx-bar"), M.fragments.ctx); legend($("ctx-legend"), M.fragments.ctx, true);
    stackBar($("sj-bar"), M.fragments.splice); legend($("sj-legend"), M.fragments.splice, true);
    gauge($("gauge"), M.strand.spec); kpis($("strand-kpis"), M.strand.kpis);
    // the orientation is drawn for a live directional call only: an unstranded library has none to draw
    if (M.strand.live) orient($("orient"), M.strand.read1_sense);
    else if ($("orient")) $("orient").textContent = "No read orientation: the library reads as unstranded.";
    if ($("strand-note")) {
      const g = M.strand.contamination_gap, ex = M.strand.exonic_all_spec;
      $("strand-note").innerHTML = `<b>Protocol: ${esc(M.strand.protocol)}.</b> ` +
        `The all-exonic model reads <span class="num">${ex.toFixed(3)}</span> vs the spliced model’s <span class="num">${M.strand.spec.toFixed(3)}</span> — a contamination gap of <span class="num">${g.toFixed(4)}</span> (larger ⇒ more unstranded gDNA drag).`;
    }
    flTable();
    stackBar($("pool-bar"), M.quant.pools); legend($("pool-legend"), M.quant.pools, true); poolTable();
    kpis($("pool-kpis"), M.quant.kpis); donut($("pool-donut"), M.quant.pools, M.quant.rna_share);
    quantNote();
    if (M.calibration) {
      kpis($("enrich-kpis"), M.calibration.enrichment_kpis);
      kpis($("density-kpis"), M.calibration.density_kpis);
      captureNote(); refTable();
    }
    geneTable();
    config();
    initCharts(); initThemeToggle(); spy();
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", boot); else boot();
})();
