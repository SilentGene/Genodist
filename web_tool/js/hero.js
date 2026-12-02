// SPDX-License-Identifier: AGPL-3.0-or-later
// Hero illustration: three genome tracks joined by shared blocks, drawn like the linear synteny plot
// (blue = same orientation, orange = inverted). Fixed, made-up coordinates; drawn in once on load.

const SVGNS = "http://www.w3.org/2000/svg";
const TRACKS = [
  { y: 34, length: 500, contigs: [] },
  { y: 150, length: 470, contigs: [300] },
  { y: 266, length: 530, contigs: [120, 410] },
];
// blocks between neighbouring tracks: [upper start, upper end, lower start, lower end, strand, identity 0..1]
const LINKS = [
  [
    [0, 70, 30, 98, "+", 0.9], [78, 150, 104, 172, "+", 0.95], [158, 200, 180, 220, "+", 0.7],
    [210, 300, 330, 238, "-", 0.85], [306, 360, 336, 384, "+", 0.8], [372, 430, 392, 446, "+", 0.95],
    [440, 500, 452, 470, "+", 0.6],
  ],
  [
    [0, 60, 16, 70, "+", 0.75], [70, 172, 80, 182, "+", 0.9], [180, 330, 410, 236, "-", 0.95],
    [338, 400, 418, 480, "+", 0.85], [404, 470, 486, 530, "+", 0.7],
  ],
];
const X0 = 20, BAR = 7;

function el(name, attrs) {
  const e = document.createElementNS(SVGNS, name);
  for (const [k, v] of Object.entries(attrs)) e.setAttribute(k, v);
  return e;
}

function draw(svg) {
  const ribbons = el("g", {}), tracks = el("g", {});
  LINKS.forEach((blocks, i) => {
    const yu = TRACKS[i].y + BAR / 2, yl = TRACKS[i + 1].y - BAR / 2, ym = (yu + yl) / 2;
    for (const [u1, u2, l1, l2, strand, identity] of blocks) {
      const [a, b, c, d] = [u1, u2, l1, l2].map((v) => X0 + v);
      // ribbon: upper edge a..b, lower edge c..d (crossed when inverted)
      const path = `M${a} ${yu} C${a} ${ym} ${c} ${ym} ${c} ${yl} L${d} ${yl} C${d} ${ym} ${b} ${ym} ${b} ${yu} Z`;
      const r = el("path", { d: path, class: `hero-ribbon ${strand === "+" ? "fwd" : "rev"}` });
      r.style.setProperty("--a", (0.25 + 0.5 * identity).toFixed(2));
      r.style.setProperty("--d", `${(500 + i * 260 + a * 1.4).toFixed(0)}ms`);
      ribbons.appendChild(r);
    }
  });
  TRACKS.forEach((t, i) => {
    const g = el("g", { class: "hero-track" });
    g.style.setProperty("--d", `${i * 120}ms`);
    g.style.transformOrigin = `${X0}px ${t.y}px`;
    g.appendChild(el("rect", { x: X0, y: t.y - BAR / 2, width: t.length, height: BAR, rx: BAR / 2 }));
    for (const c of t.contigs) g.appendChild(el("line", { x1: X0 + c, x2: X0 + c, y1: t.y - BAR / 2, y2: t.y + BAR / 2, class: "hero-sep" }));
    tracks.appendChild(g);
  });
  svg.append(ribbons, tracks);
}

const svg = document.getElementById("hero-figure");
if (svg) draw(svg);
