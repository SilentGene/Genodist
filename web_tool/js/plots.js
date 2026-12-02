// SPDX-License-Identifier: AGPL-3.0-or-later
// SVG versions of the command-line plots (genodist/plotting.py), drawn from the same data made by
// genodist.core.synteny: summary scatter, dot plot, identity profile and linear synteny.
// Colours come from CSS tokens (style.css): --fwd (same orientation), --rev (inverted), --track, --grid.

const SVGNS = "http://www.w3.org/2000/svg";

function el(name, attrs = {}, text) {
  const e = document.createElementNS(SVGNS, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text !== undefined) e.textContent = text;
  return e;
}

function bpFormat(total) {
  return total >= 2e6 ? [(v) => +(v / 1e6).toFixed(2) + "", "Mb"] : [(v) => +(v / 1e3).toFixed(1) + "", "kb"];
}

function niceTicks(max, n = 5) {
  if (max <= 0) return [0];
  const raw = max / n, mag = 10 ** Math.floor(Math.log10(raw));
  const step = [1, 2, 2.5, 5, 10].map((m) => m * mag).find((s) => s >= raw);
  const out = [];
  for (let v = 0; v <= max + 1e-9; v += step) out.push(v);
  return out;
}

function width(container) {
  return Math.max(320, Math.min(900, container.clientWidth || 900));
}

function setup(container, w, h, label) {
  container.innerHTML = "";
  container.style.position = "relative";
  const svg = el("svg", { viewBox: `0 0 ${w} ${h}`, width: "100%", role: "img", "aria-label": label, class: "plot" });
  svg.style.maxWidth = `${w}px`;
  const tip = document.createElement("div");
  tip.className = "tooltip";
  tip.hidden = true;
  container.append(svg, tip);
  const show = (e, text) => {
    const b = container.getBoundingClientRect();
    tip.hidden = false;
    tip.textContent = text;
    const x = e.clientX - b.left + 12;
    tip.style.left = `${Math.min(x, b.width - tip.offsetWidth - 4)}px`;
    tip.style.top = `${e.clientY - b.top + 12}px`;
  };
  const hide = () => (tip.hidden = true);
  return { svg, show, hide };
}

function legend(svg, x, y, strands) {
  const items = [["+", "same orientation", "var(--fwd)"], ["-", "inverted", "var(--rev)"]].filter(([s]) => strands.has(s));
  if (items.length < 2) return;
  let dx = 0;
  for (const [, label, colour] of items) {
    svg.appendChild(el("rect", { x: x + dx, y: y - 4, width: 16, height: 4, rx: 2, fill: colour }));
    svg.appendChild(el("text", { x: x + dx + 22, y: y + 1, class: "tick" }, label));
    dx += 40 + label.length * 6.5;
  }
}

function axisX(svg, x0, y0, w, total, fmt, label) {
  svg.appendChild(el("line", { x1: x0, x2: x0 + w, y1: y0, y2: y0, class: "axisline" }));
  for (const t of niceTicks(total, Math.max(3, Math.floor(w / 110)))) {
    const x = x0 + (t / total) * w;
    svg.appendChild(el("text", { x, y: y0 + 16, "text-anchor": "middle", class: "tick" }, fmt(t)));
  }
  svg.appendChild(el("text", { x: x0 + w / 2, y: y0 + 36, "text-anchor": "middle", class: "axis" }, label));
}

// ---------------------------------------------------------------- scatter ---
export function renderScatter(container, data, title) {
  const W = width(container), H = 360, m = { l: 56, r: 16, t: 34, b: 50 };
  const { svg, show, hide } = setup(container, W, H, `${title} scatter plot`);
  const pw = W - m.l - m.r, ph = H - m.t - m.b;
  const pts = data.points;
  const xs = pts.map((p) => p.x), ys = pts.map((p) => p.y);
  if (data.x_guide != null) xs.push(data.x_guide);
  if (data.y_guide != null) ys.push(data.y_guide);
  const pad = (lo, hi) => { const d = Math.max(1, (hi - lo) * 0.06); return [lo - d, hi + d]; };
  const [x0, x1] = xs.length ? pad(Math.min(...xs), Math.max(...xs)) : [0, 100];
  const [y0, y1] = ys.length ? pad(Math.min(...ys), Math.max(...ys)) : [0, 100];
  const X = (v) => m.l + ((v - x0) / (x1 - x0)) * pw, Y = (v) => m.t + ph - ((v - y0) / (y1 - y0)) * ph;
  const ticks = (lo, hi) => { const s = niceTicks(hi - lo, 5)[1] || 1; const out = []; for (let v = Math.ceil(lo / s) * s; v <= hi; v += s) out.push(+v.toFixed(6)); return out; };
  for (const t of ticks(x0, x1)) {
    svg.appendChild(el("line", { x1: X(t), x2: X(t), y1: m.t, y2: m.t + ph, class: "grid" }));
    svg.appendChild(el("text", { x: X(t), y: m.t + ph + 16, "text-anchor": "middle", class: "tick" }, String(t)));
  }
  for (const t of ticks(y0, y1)) {
    svg.appendChild(el("line", { x1: m.l, x2: m.l + pw, y1: Y(t), y2: Y(t), class: "grid" }));
    svg.appendChild(el("text", { x: m.l - 6, y: Y(t) + 4, "text-anchor": "end", class: "tick" }, String(t)));
  }
  if (data.x_guide != null) {
    svg.appendChild(el("line", { x1: X(data.x_guide), x2: X(data.x_guide), y1: m.t, y2: m.t + ph, class: "guide" }));
    svg.appendChild(el("text", { x: X(data.x_guide) + 4, y: m.t + 10, class: "tick" }, `${data.x_guide}%`));
  }
  if (data.y_guide != null) {
    svg.appendChild(el("line", { x1: m.l, x2: m.l + pw, y1: Y(data.y_guide), y2: Y(data.y_guide), class: "guide" }));
    svg.appendChild(el("text", { x: m.l + pw - 2, y: Y(data.y_guide) - 4, "text-anchor": "end", class: "tick" }, `${data.y_guide}%`));
  }
  for (const p of pts) {
    const c = el("circle", { cx: X(p.x), cy: Y(p.y), r: 5, class: "dot" });
    c.addEventListener("mousemove", (e) => show(e, `${p.label}: ${data.y_label.replace(" (%)", "")} ${p.y.toFixed(2)}, ${data.x_label.split(" (")[0]} ${p.x.toFixed(1)}`));
    c.addEventListener("mouseleave", hide);
    svg.appendChild(c);
  }
  svg.appendChild(el("text", { x: m.l + pw / 2, y: H - 8, "text-anchor": "middle", class: "axis" }, data.x_label));
  const yl = el("text", { x: 14, y: m.t + ph / 2, "text-anchor": "middle", class: "axis", transform: `rotate(-90 14 ${m.t + ph / 2})` }, data.y_label);
  svg.appendChild(yl);
  svg.appendChild(el("text", { x: m.l, y: 18, class: "title" }, `${title} — ${pts.length} ${data.directed ? "ordered " : ""}pairs`));
}

// ---------------------------------------------------------------- dot plot ---
function contigAt(axis, pos) {
  for (const [name, start, len] of axis.contigs) if (pos >= start && pos <= start + len) return [name, pos - start];
  return ["", pos];
}

export function renderDotplot(container, data, query, reference, subtitle) {
  const W = width(container), m = { l: 64, r: 16, t: data.coverage ? 68 : 52, b: 50 };
  const pw = W - m.l - m.r;
  const ph = Math.round(Math.min(620, Math.max(220, (pw * data.y.total) / Math.max(1, data.x.total))));
  const H = ph + m.t + m.b;
  const { svg, show, hide } = setup(container, W, H, `dot plot of ${query} against ${reference}`);
  const X = (v) => m.l + (v / data.x.total) * pw, Y = (v) => m.t + ph - (v / data.y.total) * ph;
  svg.appendChild(el("rect", { x: m.l, y: m.t, width: pw, height: ph, class: "frame" }));
  for (const [, start] of data.x.contigs.slice(1)) svg.appendChild(el("line", { x1: X(start), x2: X(start), y1: m.t, y2: m.t + ph, class: "grid" }));
  for (const [, start] of data.y.contigs.slice(1)) svg.appendChild(el("line", { x1: m.l, x2: m.l + pw, y1: Y(start), y2: Y(start), class: "grid" }));
  const paths = { "+": [], "-": [] };
  for (const [x1, y1, x2, y2, s] of data.segments) paths[s].push(`M${X(x1).toFixed(1)} ${Y(y1).toFixed(1)}L${X(x2).toFixed(1)} ${Y(y2).toFixed(1)}`);
  for (const [s, d] of Object.entries(paths)) if (d.length) svg.appendChild(el("path", { d: d.join(""), class: s === "+" ? "seg fwd" : "seg rev" }));
  const [fmt, unit] = bpFormat(Math.max(data.x.total, data.y.total));
  axisX(svg, m.l, m.t + ph, pw, data.x.total, fmt, `${reference} (${unit})`);
  for (const t of niceTicks(data.y.total, Math.max(3, Math.floor(ph / 90)))) svg.appendChild(el("text", { x: m.l - 6, y: Y(t) + 4, "text-anchor": "end", class: "tick" }, fmt(t)));
  svg.appendChild(el("text", { x: 14, y: m.t + ph / 2, "text-anchor": "middle", class: "axis", transform: `rotate(-90 14 ${m.t + ph / 2})` }, `${query} (${unit})`));
  svg.appendChild(el("text", { x: m.l, y: 18, class: "title" }, `${query} vs ${reference}`));
  svg.appendChild(el("text", { x: m.l, y: 36, class: "tick" }, subtitle));
  if (data.coverage) svg.appendChild(el("text", { x: m.l, y: 54, class: "tick" }, data.coverage));
  legend(svg, m.l + pw - 230, 36, new Set(data.segments.map((s) => s[4])));
  const hit = el("rect", { x: m.l, y: m.t, width: pw, height: ph, fill: "transparent" });
  hit.addEventListener("mousemove", (e) => {
    const r = svg.getBoundingClientRect(), k = W / r.width;
    const px = ((e.clientX - r.left) * k - m.l) / pw * data.x.total, py = (m.t + ph - (e.clientY - r.top) * k) / ph * data.y.total;
    const [xc, xp] = contigAt(data.x, px), [yc, yp] = contigAt(data.y, py);
    show(e, `${reference} ${xc}:${Math.round(xp).toLocaleString()}  ·  ${query} ${yc}:${Math.round(yp).toLocaleString()}`);
  });
  hit.addEventListener("mouseleave", hide);
  svg.appendChild(hit);
}

// --------------------------------------------------------- identity profile ---
export function renderProfile(container, data) {
  const W = width(container), m = { l: 48, r: 16, t: 50, b: 46 }, trackH = 64, gap = 30;
  const n = Math.max(1, data.tracks.length);
  const H = m.t + n * (trackH + gap) + m.b - gap;
  const { svg, show, hide } = setup(container, W, H, `identity along ${data.reference}`);
  const pw = W - m.l - m.r, total = data.x.total;
  const observed = data.tracks.flatMap((t) => t.bins.map((b) => b[2]).filter((v) => v !== null));
  const lo = observed.length ? Math.min(70, 5 * Math.floor(Math.min(...observed) / 5)) : 70;
  const X = (v) => m.l + (v / total) * pw;
  svg.appendChild(el("text", { x: m.l, y: 18, class: "title" }, `Identity along ${data.reference}`));
  svg.appendChild(el("text", { x: m.l, y: 36, class: "tick" }, `mean identity in ${data.bin / 1000} kb windows; gaps = not aligned`));
  data.tracks.forEach((t, i) => {
    const top = m.t + i * (trackH + gap) + 14;
    const Y = (v) => top + trackH - 14 - ((v - lo) / (100 - lo)) * (trackH - 14);
    const ident = t.identity === null ? "–" : `${t.identity.toFixed(1)}%`;
    const head = el("text", { x: m.l, y: top - 4, class: "name" }, t.name);
    svg.appendChild(head);
    svg.appendChild(el("text", { x: m.l + pw, y: top - 4, "text-anchor": "end", class: "tick" }, `aligned ${t.aligned.toFixed(1)}%, identity ${ident}`));
    for (const v of [lo, 100]) {
      svg.appendChild(el("line", { x1: m.l, x2: m.l + pw, y1: Y(v), y2: Y(v), class: "grid" }));
      svg.appendChild(el("text", { x: m.l - 6, y: Y(v) + 4, "text-anchor": "end", class: "tick" }, String(v)));
    }
    let line = "", area = "", open = false;
    for (const [s, e, v] of t.bins) {
      if (v === null) { open = false; continue; }
      const [a, b, y] = [X(s).toFixed(1), X(e).toFixed(1), Y(v).toFixed(1)];
      line += `${open ? "L" : "M"}${a} ${y}L${b} ${y}`;
      area += `M${a} ${Y(lo).toFixed(1)}L${a} ${y}L${b} ${y}L${b} ${Y(lo).toFixed(1)}Z`;
      open = true;
    }
    svg.appendChild(el("path", { d: area, class: "wash" }));
    svg.appendChild(el("path", { d: line, class: "profile" }));
    const hit = el("rect", { x: m.l, y: top, width: pw, height: trackH - 14, fill: "transparent" });
    hit.addEventListener("mousemove", (e) => {
      const r = svg.getBoundingClientRect(), k = W / r.width;
      const pos = (((e.clientX - r.left) * k - m.l) / pw) * total;
      const b = t.bins.find((x) => pos >= x[0] && pos < x[1]);
      if (!b) return hide();
      const [c, p] = contigAt(data.x, b[0]);
      show(e, `${t.name} on ${c}:${Math.round(p).toLocaleString()}–${Math.round(p + b[1] - b[0]).toLocaleString()}: ` +
        (b[2] === null ? "not aligned" : `${b[2].toFixed(1)}% identity, ${(100 * b[3]).toFixed(0)}% aligned`));
    });
    hit.addEventListener("mouseleave", hide);
    svg.appendChild(hit);
  });
  const [fmt, unit] = bpFormat(total);
  axisX(svg, m.l, H - m.b + 6, pw, total, fmt, `${data.reference} (${unit})`);
}

// ----------------------------------------------------------- linear synteny ---
export function renderLinear(container, data, subtitle) {
  const g = data.genomes, n = g.length;
  const labelW = Math.min(200, 16 + Math.max(...g.map((x) => x.name.length)) * 7);
  const W = width(container), m = { l: labelW, r: 16, t: 56, b: 50 }, rowH = 96, bar = 7;
  const H = m.t + (n - 1) * rowH + m.b + bar;
  const { svg, show, hide } = setup(container, W, H, `linear synteny plot of ${n} genomes`);
  const pw = W - m.l - m.r, longest = Math.max(...g.map((x) => x.total));
  const X = (v) => m.l + (v / longest) * pw, Yc = (i) => m.t + i * rowH;
  const idents = data.links.flatMap((l) => l.blocks.map((b) => b[5]));
  const lo = idents.length ? Math.min(...idents) : 0;
  const alpha = (v) => 0.18 + 0.55 * Math.max(0, Math.min(1, lo < 100 ? (v - lo) / (100 - lo) : 1));
  const strands = new Set();
  for (const link of data.links) {
    const i = link.upper, yu = Yc(i) + bar, yl = Yc(i + 1) - bar;
    for (const [u1, u2, l1, l2, s, v] of link.blocks) {
      strands.add(s);
      const lower = s === "+" ? `L${X(l2)} ${yl}L${X(l1)} ${yl}` : `L${X(l1)} ${yl}L${X(l2)} ${yl}`;
      const p = el("path", { d: `M${X(u1)} ${yu}L${X(u2)} ${yu}${lower}Z`, class: s === "+" ? "ribbon fwd" : "ribbon rev", "fill-opacity": alpha(v).toFixed(2) });
      p.addEventListener("mousemove", (e) => {
        const [uc, up] = contigAt(g[i], u1), [lc, lp] = contigAt(g[i + 1], l1);
        show(e, `${g[i].name} ${uc}:${Math.round(up).toLocaleString()} (${((u2 - u1) / 1000).toFixed(1)} kb) ↔ ` +
          `${g[i + 1].name} ${lc}:${Math.round(lp).toLocaleString()} (${((l2 - l1) / 1000).toFixed(1)} kb), ` +
          `${v.toFixed(1)}% identity${s === "-" ? ", inverted" : ""}`);
      });
      p.addEventListener("mouseleave", hide);
      svg.appendChild(p);
    }
  }
  g.forEach((x, i) => {
    svg.appendChild(el("rect", { x: X(0), y: Yc(i) - bar, width: X(x.total) - X(0), height: 2 * bar, rx: 2, class: "track" }));
    for (const [, start] of x.contigs.slice(1)) svg.appendChild(el("line", { x1: X(start), x2: X(start), y1: Yc(i) - bar, y2: Yc(i) + bar, class: "contigsep" }));
    svg.appendChild(el("text", { x: m.l - 8, y: Yc(i) + 4, "text-anchor": "end", class: "name" }, x.name));
  });
  const [fmt, unit] = bpFormat(longest);
  axisX(svg, m.l, H - m.b + 6, pw, longest, fmt, `position (${unit})`);
  svg.appendChild(el("text", { x: m.l, y: 18, class: "title" }, `Synteny — ${n} genomes`));
  svg.appendChild(el("text", { x: m.l, y: 36, class: "tick" }, subtitle));
  legend(svg, m.l + pw - 230, H - 10, new Set([...strands, "+"]));
}

/** Serialise a rendered plot (resolving CSS colours) for download. */
export function svgBlob(container) {
  const svg = container.querySelector("svg");
  const copy = svg.cloneNode(true);
  const src = svg.querySelectorAll("*"), dst = copy.querySelectorAll("*");
  src.forEach((node, i) => {
    const cs = getComputedStyle(node);
    for (const p of ["fill", "fill-opacity", "stroke", "stroke-width", "stroke-linecap", "opacity", "font-size", "font-family", "font-weight"])
      dst[i].style.setProperty(p, cs.getPropertyValue(p));
  });
  copy.setAttribute("xmlns", SVGNS);
  copy.setAttribute("width", svg.viewBox.baseVal.width);
  copy.setAttribute("height", svg.viewBox.baseVal.height);
  copy.style.background = getComputedStyle(document.body).backgroundColor;
  return new Blob([new XMLSerializer().serializeToString(copy)], { type: "image/svg+xml" });
}
