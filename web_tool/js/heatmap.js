// SPDX-License-Identifier: AGPL-3.0-or-later
// Clustered heatmap as SVG: rows/columns in UPGMA order (computed in Python, as in the CLI),
// one-hue sequential blue ramp (light = low, dark = high), grey NA cells, hover tooltip.

const RAMP = ["#cde2fb", "#9ec5f4", "#6da7ec", "#3987e5", "#256abf", "#184f95", "#0d366b"];
const SVGNS = "http://www.w3.org/2000/svg";

function hex(c) {
  return [1, 3, 5].map((i) => parseInt(c.slice(i, i + 2), 16));
}
function color(t) {
  const x = Math.min(1, Math.max(0, t)) * (RAMP.length - 1);
  const i = Math.min(RAMP.length - 2, Math.floor(x));
  const [a, b] = [hex(RAMP[i]), hex(RAMP[i + 1])];
  const f = x - i;
  return `rgb(${a.map((v, k) => Math.round(v + (b[k] - v) * f)).join(",")})`;
}
function isDark(rgb) {
  const [r, g, b] = rgb.match(/\d+/g).map(Number);
  return 0.2126 * r + 0.7152 * g + 0.0722 * b < 140;
}
function el(name, attrs = {}, text) {
  const e = document.createElementNS(SVGNS, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  if (text !== undefined) e.textContent = text;
  return e;
}

export function renderHeatmap(container, { names, values, order, label, query, coverage, coverage_label }) {
  container.innerHTML = "";
  const n = names.length;
  const cell = n <= 12 ? 46 : n <= 30 ? 30 : Math.max(6, Math.floor(760 / n));
  const showValues = n <= 30;
  const font = Math.max(8, Math.min(13, Math.round(cell * 0.32)));
  const off = values.flatMap((row, i) => row.filter((v, j) => i !== j && v !== null));
  const vmin = off.length ? Math.min(99, Math.floor(Math.min(...off))) : 0;
  const scale = (v) => (v - vmin) / (100 - vmin || 1);
  const labelW = Math.min(240, 12 + Math.max(...names.map((s) => s.length)) * font * 0.62);
  const top = 70, left = labelW, size = n * cell;
  const svg = el("svg", { width: left + size + 20, height: top + size + labelW, role: "img",
                          "aria-label": `${label} heatmap of ${n} genomes` });

  // colour bar (top), ticks above
  const gid = `grad${Math.random().toString(36).slice(2)}`;
  const defs = el("defs"), grad = el("linearGradient", { id: gid });
  RAMP.forEach((c, i) => grad.appendChild(el("stop", { offset: `${(100 * i) / (RAMP.length - 1)}%`, "stop-color": c })));
  defs.appendChild(grad); svg.appendChild(defs);
  const barW = Math.min(220, Math.max(140, size * 0.5));
  svg.appendChild(el("rect", { x: left, y: 34, width: barW, height: 10, fill: `url(#${gid})`, rx: 2 }));
  svg.appendChild(el("text", { x: left, y: 28, class: "tick" }, String(vmin)));
  svg.appendChild(el("text", { x: left + barW, y: 28, class: "tick", "text-anchor": "end" }, "100"));
  svg.appendChild(el("text", { x: left + barW + 8, y: 43, class: "axis" }, label));

  const tip = document.createElement("div");
  tip.className = "tooltip";
  tip.hidden = true;
  container.style.position = "relative";

  order.forEach((i, r) => {
    svg.appendChild(el("text", { x: left - 6, y: top + r * cell + cell / 2 + font * 0.35, class: "name",
                                 "text-anchor": "end", "font-size": font }, names[i]));  // prettier-ignore
    order.forEach((j, c) => {
      const v = values[i][j];
      const fill = v === null ? "var(--na)" : color(scale(v));
      const rect = el("rect", { x: left + c * cell + 1, y: top + r * cell + 1, width: cell - 2, height: cell - 2,
                                fill, rx: cell > 12 ? 3 : 0, class: "cell" });  // prettier-ignore
      let text = `${names[i]} vs ${names[j]}: ${v === null ? "NA (not estimated)" : v.toFixed(2)}`;
      if (query && i !== j) text += `  (row = ${query})`;
      const cov = i !== j && coverage?.[i]?.[j];
      if (cov) {
        const pct = (x) => (x === null ? "NA" : `${x.toFixed(1)}%`);
        text += `\n${coverage_label}: ${pct(cov[0])} of ${names[i]}, ${pct(cov[1])} of ${names[j]}`;
      }
      rect.addEventListener("mousemove", (e) => {
        tip.hidden = false;
        tip.textContent = text;
        const b = container.getBoundingClientRect();
        tip.style.left = `${e.clientX - b.left + 12}px`;
        tip.style.top = `${e.clientY - b.top + 12}px`;
      });
      rect.addEventListener("mouseleave", () => (tip.hidden = true));
      svg.appendChild(rect);
      if (showValues) {
        const s = v === null ? "NA" : v >= 100 ? "100" : v.toFixed(1);
        svg.appendChild(el("text", { x: left + c * cell + cell / 2, y: top + r * cell + cell / 2 + font * 0.35,
                                     "text-anchor": "middle", "font-size": font * 0.9, "pointer-events": "none",
                                     class: v !== null && isDark(fill) ? "val dark" : "val" }, s));  // prettier-ignore
      }
    });
    const x = left + r * cell + cell / 2 + font * 0.35, y = top + size + 6;
    svg.appendChild(el("text", { x, y, transform: `rotate(-90 ${x} ${y})`, "text-anchor": "end",
                                 class: "name", "font-size": font }, names[i]));  // prettier-ignore
  });
  container.appendChild(svg);
  container.appendChild(tip);
}
