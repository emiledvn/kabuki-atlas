"use strict";
/* Turns a figure of the page into one SVG file, with real text and shapes, always in light colours.
   Rows, legends and tables are read from the page as laid out; canvases are drawn again through a context that writes SVG. */
const Figure = (() => {
  const n1 = v => String(Math.round(v * 10) / 10), esc = s => s.replace(/[&<>"]/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
  const dab = Object.assign(document.createElement("canvas"), { width: 1, height: 1 }).getContext("2d", { willReadFrequently: true }), seen = new Map();
  /* Any CSS colour as plain hex and opacity, which every drawing program reads. */
  const paint = c => { if (!seen.has(c)) { dab.clearRect(0, 0, 1, 1); dab.fillStyle = c; dab.fillRect(0, 0, 1, 1); const [r, g, b, a] = dab.getImageData(0, 0, 1, 1).data; seen.set(c, [a ? "#" + [r, g, b].map(v => v.toString(16).padStart(2, "0")).join("") : "none", a / 255]); } return seen.get(c); };
  const FONT = "Helvetica,Arial,sans-serif", fontOf = f => { const m = f.match(/(?:(\d{3}|bold)\s+)?([\d.]+)px/); return [m?.[1] || "400", +(m?.[2] || 13)]; };
  const letters = (x, y, text, { size, weight, anchor = "start", fill, alpha = 1, halo = "", turn = "" }) => `<text x="${n1(x)}" y="${n1(y)}" font-size="${n1(size)}"${+weight > 500 || weight === "bold" ? ' font-weight="bold"' : ""}${anchor === "start" ? "" : ` text-anchor="${anchor}"`} fill="${fill}"${alpha < 1 ? ` fill-opacity="${n1(alpha)}"` : ""}${halo}${turn}>${esc(text)}</text>`;

  /* The part of a canvas context that the portal uses. */
  const context = (width, height) => {
    const out = [], ruler = document.createElement("canvas").getContext("2d"); let path = "", spot = null, run = null, at = { x: 0, y: 0, turn: 0 }; const kept = [];
    const flush = () => { if (run) out.push(`<path d="${run.d.join("")}" fill="${run.fill}"${run.alpha < 1 ? ` fill-opacity="${run.alpha}"` : ""}/>`); run = null; };
    const g = { canvas: { clientWidth: width, clientHeight: height }, fillStyle: "#000", strokeStyle: "#000", lineWidth: 1, globalAlpha: 1, font: "13px sans-serif", textAlign: "left", lineJoin: "miter",
      clearRect() {}, setTransform() {}, save() { kept.push({ ...at }); }, restore() { at = kept.pop(); }, translate(x, y) { at.x += x; at.y += y; }, rotate(a) { at.turn += a; },
      measureText(t) { ruler.font = g.font; return ruler.measureText(t); },
      beginPath() { path = ""; spot = null; }, moveTo(x, y) { path += `M${n1(x)} ${n1(y)}`; }, lineTo(x, y) { path += `L${n1(x)} ${n1(y)}`; }, arc(x, y, r) { spot = [x, y, r]; },
      shape(look) { flush(); out.push(spot ? `<circle cx="${n1(spot[0])}" cy="${n1(spot[1])}" r="${n1(spot[2])}" ${look}/>` : `<path d="${path}" ${look}/>`); },
      fill() { const [c, a] = paint(g.fillStyle); g.shape(`fill="${c}"${a * g.globalAlpha < 1 ? ` fill-opacity="${+(a * g.globalAlpha).toFixed(2)}"` : ""}`); },
      stroke() { const [c] = paint(g.strokeStyle); g.shape(`fill="none" stroke="${c}" stroke-width="${g.lineWidth}"`); },
      fillRect(x, y, w, h) { const [c, a] = paint(g.fillStyle), alpha = +(a * g.globalAlpha).toFixed(2); if (!run || run.fill !== c || run.alpha !== alpha) { flush(); run = { fill: c, alpha, d: [] }; } run.d.push(`M${n1(x)} ${n1(y)}h${n1(w)}v${n1(h)}h${n1(-w)}z`); },
      write(t, x, y, halo) { flush(); const [weight, size] = fontOf(g.font), turn = at.turn ? ` transform="translate(${n1(at.x)} ${n1(at.y)}) rotate(${n1(at.turn * 180 / Math.PI)})"` : "";
        out.push(letters(x, y, t, { size, weight, anchor: { center: "middle", right: "end" }[g.textAlign] || "start", fill: paint(halo ? g.strokeStyle : g.fillStyle)[0], halo: halo ? ` stroke="${paint(g.strokeStyle)[0]}" stroke-width="${g.lineWidth}" stroke-linejoin="round"` : "", turn })); },
      dots(places, r) { flush(); const [c, a] = paint(g.fillStyle), alpha = +(a * g.globalAlpha).toFixed(2); if (places.length) out.push(`<path d="${places.map(([x, y]) => `M${n1(x)} ${n1(y)}h.01`).join("")}" fill="none" stroke="${c}" stroke-width="${(2 * r).toFixed(2)}" stroke-linecap="round"${alpha < 1 ? ` stroke-opacity="${alpha}"` : ""}/>`); },
      strokeText(t, x, y) { g.write(t, x, y, true); }, fillText(t, x, y) { g.write(t, x, y, false); }, end() { flush(); return out.join("\n"); } };
    return g; };

  /* Lines of a piece of text as the browser broke them. */
  const lines = node => { const range = document.createRange(), found = [], text = node.data; let line = null;
    for (const m of text.matchAll(/\S+\s*/g)) { range.setStart(node, m.index); range.setEnd(node, m.index + m[0].trimEnd().length); const b = range.getBoundingClientRect(); if (!b.width) continue;
      if (line && Math.abs(line.top - b.top) < 3) { line.text += line.gap + m[0].trimEnd(); line.right = b.right; } else found.push(line = { text: m[0].trimEnd(), left: b.left, right: b.right, top: b.top, height: b.height }); line.gap = /\s$/.test(m[0]) ? " " : ""; }
    return found; };
  const tone = (node, name) => { const t = document.createElement("i"); t.style.cssText = `position:static;color:var(${name})`; node.append(t); const c = paint(getComputedStyle(t).color)[0]; t.remove(); return c; };
  const walk = (node, from, out, faint) => {
    if (node.nodeType === 3) { if (!node.data.trim()) return; const s = getComputedStyle(node.parentElement), size = parseFloat(s.fontSize), [fill, a] = paint(s.color), side = { center: "middle", right: "end", end: "end" }[s.textAlign] || "start";
      for (const l of lines(node)) { const x = side === "middle" ? (l.left + l.right) / 2 : side === "end" ? l.right : l.left; out.push(letters(x - from.x, l.top + l.height * 0.5 + size * 0.34 - from.y, l.text, { size, weight: s.fontWeight, anchor: side, fill, alpha: a * faint })); } return; }
    if (node.nodeType !== 1) return; const s = getComputedStyle(node); if (s.display === "none" || s.visibility === "hidden") return;
    const b = node.getBoundingClientRect(), alpha = faint * parseFloat(s.opacity), x = b.x - from.x, y = b.y - from.y, w = b.width, h = b.height, see = alpha < 1 ? ` opacity="${alpha.toFixed(2)}"` : "";
    if (node.tagName === "CANVAS") { out.push(`<g transform="translate(${n1(x)} ${n1(y)})">${node.drawing}</g>`); return; }
    if (w && h || s.borderTopWidth !== "0px") { const [back, a] = paint(s.backgroundColor), wide = parseFloat(s.borderTopWidth), left = parseFloat(s.borderLeftWidth), k = node.classList;
      if (k.contains("ramp")) { const id = "ramp" + out.length, tones = k.contains("both") ? ["--low", "--mid", "--high"] : k.contains("own") ? ["--r0", "--high"] : ["--r0", "--r1", "--r2"], stops = tones.map((v, i) => `<stop offset="${i / (tones.length - 1)}" stop-color="${tone(node, v)}"/>`); out.push(`<linearGradient id="${id}">${stops.join("")}</linearGradient><rect x="${n1(x)}" y="${n1(y)}" width="${n1(w)}" height="${n1(h)}" rx="5" fill="url(#${id})"/>`); }
      else if (k.contains("span")) out.push(`<path d="M${n1(x)} ${n1(y + h / 2)}h${n1(w)}" stroke="${tone(node, "--k")}" stroke-width="2" stroke-dasharray="4 5"${see}/>`);
      else if (s.transform !== "none" && k.contains("edge")) out.push(`<path d="M${n1(x + w / 2)} ${n1(y)}L${n1(x + w)} ${n1(y + h / 2)}L${n1(x + w / 2)} ${n1(y + h)}L${n1(x)} ${n1(y + h / 2)}z" fill="${back}"${see}/>`);
      else { const round = Math.min(parseFloat(s.borderTopLeftRadius) * (s.borderTopLeftRadius.endsWith("%") ? w / 100 : 1) || 0, w / 2, h / 2), all = wide > 0 && left > 0 && s.borderTopStyle === "solid", inset = /inset/.test(s.boxShadow);
        if (a > 0 || all || inset) { const line = all ? paint(s.borderTopColor)[0] : inset ? paint(s.boxShadow.match(/^(.*?\))/)[1])[0] : "", t = all ? wide : inset ? 2 : 0;
          if (!all && !inset && /0px 0px 0px 2px/.test(s.boxShadow)) out.push(`<rect x="${n1(x - 2)}" y="${n1(y - 2)}" width="${n1(w + 4)}" height="${n1(h + 4)}" rx="${n1(round + 2)}" fill="#fff"/>`);
          out.push(`<rect x="${n1(x + t / 2)}" y="${n1(y + t / 2)}" width="${n1(Math.max(0, w - t))}" height="${n1(Math.max(0, h - t))}"${round ? ` rx="${n1(Math.max(0, round - t / 2))}"` : ""} fill="${a > 0 ? back : "none"}"${line ? ` stroke="${line}" stroke-width="${t}"` : ""}${see}/>`); }
        else if (left > 0 && !wide) out.push(`<path d="M${n1(x + left / 2)} ${n1(y)}v${n1(h)}" stroke="${paint(s.borderLeftColor)[0]}" stroke-width="${left}"${s.borderLeftStyle === "dashed" ? ' stroke-dasharray="4 3"' : ""}/>`);
        else if (wide > 0) out.push(`<path d="M${n1(x)} ${n1(y)}h${n1(w)}" stroke="${paint(s.borderTopColor)[0]}" stroke-width="${wide}"/>`); }
      if (k.contains("cutl")) out.push(`<path d="M${n1(x)} ${n1(y + h / 2 - 6)}l-6 6l6 6z" fill="${back}"${see}/>`); if (k.contains("cutr")) out.push(`<path d="M${n1(x + w)} ${n1(y + h / 2 - 6)}l6 6l-6 6z" fill="${back}"${see}/>`); }
    node.childNodes.forEach(c => walk(c, from, out, alpha)); };

  /* `nodes` as one picture. `foot` lines say where it comes from. `within` runs a drawing with the colours of the picture's own box. */
  const make = (nodes, title, foot, within, width = 0) => {
    const wide = width || (innerWidth > 860 ? 940 : 480), host = document.createElement("div"); host.className = "paper"; host.style.width = wide + "px";
    const head = document.createElement("h3"); head.textContent = title; if (title) host.append(head);
    const originals = nodes.flatMap(n => [...(n.tagName === "CANVAS" ? [n] : n.querySelectorAll("canvas"))]);
    nodes.forEach(n => host.append(n.cloneNode(true))); const last = document.createElement("div"); last.className = "foot"; foot.forEach(t => { const p = document.createElement("p"); p.textContent = t; last.append(p); }); host.append(last);
    host.querySelectorAll(".skipSvg,button,select,input,label").forEach(x => x.remove()); document.body.append(host);
    try { return within(host, () => { [...host.querySelectorAll("canvas")].forEach((c, i) => { const w = c.clientWidth, h = originals[i].tall(w), g = context(w, h); c.style.height = h + "px"; originals[i].drawOn(g, w, h); c.drawing = g.end(); });
      const from = host.getBoundingClientRect(), out = []; host.childNodes.forEach(n => walk(n, from, out, 1)); const h = Math.ceil(from.height);
      return `<svg xmlns="http://www.w3.org/2000/svg" width="${wide}" height="${h}" viewBox="0 0 ${wide} ${h}" font-family="${FONT}"><title>${esc(title)}</title>\n<rect width="${wide}" height="${h}" fill="#fff"/>\n${out.join("\n")}\n</svg>\n`; }); } finally { host.remove(); } };
  return { make };
})();
