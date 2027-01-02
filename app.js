"use strict";
{
/* ---------- small helpers ---------- */
const $ = (s, r = document) => r.querySelector(s);
const main = $("#main"), tip = $("#tip");
/* Builds an element. Text always goes in as text, never as markup. */
const el = (tag, props = {}, ...kids) => {
  const [name, ...cls] = tag.split("."), [kind, id] = name.split("#"), node = document.createElement(kind || "div");
  if (id) node.id = id;
  if (cls.length) node.className = cls.join(" ");
  for (const [k, v] of Object.entries(props)) {
    if (v === undefined || v === null || v === false) continue;
    if (k === "to") node.setAttribute("href", "#" + v);
    else if (k.startsWith("on")) node.addEventListener(k.slice(2), v);
    else if (k === "style") for (const [p, x] of Object.entries(v)) node.style.setProperty(p, x);
    else if (k === "href" && v[0] === "#") node.setAttribute(k, here(v.slice(1)));
    else node.setAttribute(k, v === true ? "" : v);
  }
  node.append(...kids.flat(9).filter(x => x !== null && x !== undefined && x !== false));
  return node;
};
/* Every species is a section with its own genes and comparisons. Links stay inside the section; "to" crosses over. */
let section = "";
const here = to => "#" + (section ? section + "-" : "") + to, cross = (key, to) => (key ? key + "-" : "") + to;
/* Replaces what a box holds; anything empty is skipped, so conditions can be written in line. */
const sameControl = n => n.id || n.tagName + n.textContent;
const fill = (box, ...kids) => { const was = document.activeElement, held = was && was !== box && box.contains(was) ? sameControl(was) : null;
  box.replaceChildren(...kids.flat(9).filter(x => x !== null && x !== undefined && x !== false));
  if (held) [...box.querySelectorAll("a,button,input,select,summary,textarea")].find(n => sameControl(n) === held)?.focus({ preventScroll: true }); };
/* The release of this copy of the code, from its own address. Every file is asked for under it, so that a browser never mixes two releases. */
const RELEASE = new URL(document.currentScript.src).searchParams.get("v") || "", stamped = path => RELEASE ? `${path}?v=${RELEASE}` : path;
const cache = new Map(), base = () => section ? `data/${section}/` : "data/";
/* Large files are stored compressed. Some hosts unpack them on the way, so the first two bytes decide. */
const unpack = async r => { const raw = await r.arrayBuffer(), head = new Uint8Array(raw, 0, 2); return head[0] === 31 && head[1] === 139 ? new Response(new Blob([raw]).stream().pipeThrough(new DecompressionStream("gzip"))).json() : JSON.parse(new TextDecoder().decode(raw)); };
const get = path => {
  if (!cache.has(path)) cache.set(path, fetch(stamped(path)).then(r => { if (!r.ok) throw new Error(`${path}: ${r.status}`); return path.endsWith(".gz") ? unpack(r) : r.json(); })
    .catch(e => { cache.delete(path); throw e; }));
  return cache.get(path);
};
/* Every gene in every cell of a map. A file holds many genes behind a header; one gene is two compressed streams (see `pack` in build.py). */
const bytes = path => { if (!cache.has(path)) cache.set(path, fetch(stamped(path)).then(r => { if (!r.ok) throw new Error(`${path}: ${r.status}`); return r.arrayBuffer(); }).catch(e => { cache.delete(path); throw e; })); return cache.get(path); };
const inflate = async part => new Uint8Array(await new Response(new Blob([part]).stream().pipeThrough(new DecompressionStream("deflate"))).arrayBuffer());
const inCells = async (id, m, i) => { const raw = await bytes(`${base()}cells/${id}/${i % m.genes.files}.bin`), size = new DataView(raw).getUint32(0, true), head = JSON.parse(new TextDecoder().decode(new Uint8Array(raw, 4, size))); let at = 4 + size;
  for (const [g, [top, a, b]] of Object.entries(head).sort((x, y) => x[0] - y[0])) { if (+g !== i) { at += a + b; continue; }
    const [seen, own] = await Promise.all([inflate(raw.slice(at, at + a)), inflate(raw.slice(at + a, at + a + b))]), shade = new Uint8Array(m.x.length); let k = 0;
    for (let j = 0; j < shade.length; j++) if (seen[j >> 3] & (128 >> (j & 7))) shade[j] = own[k++]; return { top, shade }; }
  return null; };
/* A kept setting counts only if it has the form of the usual one: an older release, or another site at this address, may have left anything. */
const fitting = (x, d) => d === undefined ? typeof x === "string" ? x : d : d === null ? typeof x === "number" ? x : d : Array.isArray(d) ? Array.isArray(x) ? x.filter(v => typeof v === "string") : d : typeof d === "object" ? x && typeof x === "object" ? Object.fromEntries(Object.entries(d).map(([k, v]) => [k, fitting(x[k], v)])) : d : typeof x === typeof d && !(typeof x === "number" && !(x >= 0)) ? x : d;
const store = { get(k, d) { try { return fitting(JSON.parse(localStorage.getItem("kabuki-" + k)), d); } catch { return d; } },
  clear() { try { Object.keys(localStorage).filter(k => k.startsWith("kabuki-")).forEach(k => localStorage.removeItem(k)); } catch { /* nothing kept */ } },
  set(k, v) { try { localStorage.setItem("kabuki-" + k, JSON.stringify(v)); } catch { /* not available: settings last for this visit */ } } };
const { slug, fc, pv, count, lost, bySystem } = Evidence;
const r2 = v => { const t = v.toFixed(2); return t === "-0.00" ? "0.00" : t.replace("-", "−"); };
const colour = c => `var(--${lost(c)})`;
const median = a => { const s = [...a].sort((x, y) => x - y), m = s.length >> 1; return s.length % 2 ? s[m] : (s[m - 1] + s[m]) / 2; };
const short = (v, d = 2) => v !== 0 && Math.abs(v) < 0.1 ? v.toPrecision(1) : v.toFixed(d);
const nice = c => c.replace(/_/g, " "), cellName = c => A.class_names?.[c] || nice(c);

let A, genes, upper;                                   // index, gene names, upper-case names for search
const S = { fdr: store.get("fdr", 0.05), lfc: store.get("lfc", 0), strict: false, raw: store.get("raw", 1), show: store.get("show", ["KMT2D", "KDM6A"]), rep: false, open: innerWidth > 860, gene: null };
/* A link can hold the state of its page (see `pack` in evidence.js). `given` is what the link asked for, `view` what the page shows now.
   What a link asks for lasts for this visit and is not kept as the reader's own setting. */
let given = new Map(), view = null;
const asked = k => given.get(k)?.[0], askedNumber = k => { const v = parseFloat((asked(k) ?? "").replace("p", ".")); return v >= 0 ? v : null; };
/* A gene in a link: as this atlas writes it, else in other letter case or by a former name. */
const linked = x => { const i = genes.findIndex(g => slug(g) === x); return i >= 0 ? i : find(x) ?? -1; };
const askedGenes = k => given.has(k) ? given.get(k).map(linked).filter(i => i >= 0) : null;
const askedSet = (k, list) => { const x = asked(k); return x === undefined ? undefined : list.find(d => slug(d.id) === x)?.id; };
/* The reader's own settings, kept while those of a link are in use. */
const BORROWED = { fdr: v => `FDR < ${v}`, strict: v => VERSIONS[v ? 1 : 0][1].toLowerCase(), rep: v => v ? "tested comparisons only" : "all comparisons", show: v => v.length ? `${v.map(g => cased(g)).join(", ")} models` : "no model selected", lfc: v => `|log2 fold change| ≥ ${v}`, raw: v => `|log2 fold change| ≥ ${v} where not replicated` };
/* The two versions of every comparison that has flagged samples: [name in links, words]. The second leaves these samples out. */
const VERSIONS = [["all", "All samples"], ["unflagged", "Without flagged samples"]];
let mine = {}, lent = {};
const borrowed = () => Object.keys(lent).filter(k => String(S[k]) === String(lent[k]) && String(S[k]) !== String(mine[k]));
const adopt = () => { const before = Object.fromEntries(Object.keys(BORROWED).map(k => [k, S[k]])), kept = borrowed(); take();
  for (const k in BORROWED) if (String(S[k]) !== String(before[k])) { if (!kept.includes(k)) mine[k] = before[k]; lent[k] = S[k]; } };
const take = () => {
  const share = v => v > 0 && v <= 1 ? v : null, n = { fdr: share(askedNumber("fdr")), lfc: askedNumber("lfc"), raw: askedNumber("raw") }; for (const k in n) if (n[k] !== null) S[k] = n[k];
  if (given.has("samples")) S.strict = asked("samples") === "unflagged"; if (given.has("replicated")) S.rep = asked("replicated") === "yes"; if (given.has("show")) S.show = given.get("show").filter(g => ["KMT2D", "KDM6A", "UTY", "KDM6B"].includes(g));
  if (given.has("mark")) S.gene = genes[askedGenes("mark")[0]] ?? null; if (given.has("label")) LOOK.genes = askedGenes("label").map(i => genes[i]); if (askedNumber("auto") !== null) LOOK.auto = askedNumber("auto");
  if (given.has("lists")) { SET.how = asked("lists") === "top" ? "top" : "fdr"; SET.auto = false; SET.chosen = true; } if (askedNumber("top")) SET.top = askedNumber("top"); if (askedNumber("count") !== null) SET.low = askedNumber("count");
  if (given.has("exact")) SET.exact = asked("exact") === "yes"; if (given.has("single")) SET.single = asked("single") === "yes"; };
/* The public address of this atlas, if the build knows it, else wherever it is open now. */
const addressOf = path => (A.address || location.href.replace(/#.*/, "")) + path;
const viewLink = () => addressOf("#" + Evidence.unpack(decodeURIComponent(location.hash.slice(1)))[0] + Evidence.pack(view?.() || []));
/* Gene names as this species writes them, and what was lost in the mutant samples of a dataset. */
const cased = g => Evidence.cased(A, g);
const mutant = d => { const all = d.samples.condition.map((c, i) => c === "case" ? d.samples.genotype?.[i] || "" : "").join(" ").toUpperCase(), found = ["KMT2D", "KDM6A", "KDM6B", "UTY"].filter(g => all.includes(g)); return found.length ? found.map(cased).join(" or ") + " mutant" : "Mutant"; };
/* What ties the comparisons of one system together. */
const kinship = () => Evidence.kinship(A);
const data = id => A.datasets.find(d => d.id === id);
const whole = d => d.quality || d.samples;
const versus = (c, strict = S.strict) => Evidence.versus(c, strict), tested = (c, strict = S.strict) => Evidence.tested(c, strict);
/* How many samples of a comparison are flagged, unless they are left out. */
const flags = c => S.strict ? "" : Evidence.flags(c);
const known = name => { const i = upper.indexOf(name.toUpperCase()); return i < 0 ? null : i; };
const formerly = name => Evidence.former(name).map(known).filter(i => i !== null);
/* A gene by name. An old name counts only if it stands for one gene. */
const find = name => { const i = known(name), old = i === null ? formerly(name) : []; return i ?? (old.length === 1 ? old[0] : null); };

/* What a typed list means: genes found, names that changed, names that stand for two genes, and names not here. */
const understand = names => { const found = [], renamed = [], unclear = [], lost = []; for (const n of names) { const i = known(n), old = i === null ? formerly(n) : [];
  if (i !== null) found.push(i); else if (old.length === 1) { found.push(old[0]); renamed.push(`${n.toUpperCase()} is now ${genes[old[0]]}. `); } else if (old.length) unclear.push(`${n.toUpperCase()} can mean ${old.map(k => genes[k]).join(" or ")}: type the one you mean. `); else lost.push(n); }
  return { found: [...new Set(found)], say: renamed.join("") + unclear.join("") + (lost.length ? `Not in the atlas: ${lost.slice(0, 30).join(", ")}${lost.length > 30 ? ` and ${lost.length - 30} more` : ""}. Try the current official name. ` : "") }; };

/* ---------- tooltip ---------- */
const hint = (x, y, ...content) => {
  tip.replaceChildren(...content); tip.hidden = false;
  const w = tip.offsetWidth, h = tip.offsetHeight;
  tip.style.left = Math.max(8, Math.min(innerWidth - w - 8, x - w / 2)) + "px";
  tip.style.top = (y - h - 14 < 8 ? y + 18 : y - h - 14) + "px";
};
const unhint = () => { tip.hidden = true; };
addEventListener("scroll", unhint, { passive: true });
addEventListener("pointerdown", e => { if (!e.target.closest("#tip,canvas,.pt")) unhint(); });

/* ---------- dot rows ---------- */
const ticks = (lo, hi) => {
  const step = [0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 50].find(s => (hi - lo) / s <= 6) || 100, out = [];
  for (let v = Math.ceil(lo / step) * step; v <= hi + 1e-9; v += step) out.push(Math.round(v * 100) / 100);
  return out;
};
const scale = (lo, hi) => v => Math.max(0, Math.min(100, 100 * (v - lo) / (hi - lo)));
const axis = (lo, hi, title) => { const x = scale(lo, hi);
  return el("div.axis", {}, el("span", {}, title), el("div.ticks", { "aria-hidden": "true" }, ticks(lo, hi).map(t => el("span", { style: { left: x(t) + "%" } }, String(t).replace("-", "−")))), el("span")); };
const grid = (lo, hi) => { const x = scale(lo, hi); return ticks(lo, hi).map(t => el(t === 0 ? "em.zero" : "em", { style: { left: x(t) + "%" } })); };

/* One row per group of samples: every sample is a dot, the bar is the median, the red line is the quality limit. */
const logTicks = (lo, hi) => { const all = [-3, -2, -1, 0, 1, 2, 3, 4, 5].flatMap(p => [1, 2, 5].map(m => +(m * 10 ** p).toPrecision(1))).filter(v => Math.log10(v) >= lo && Math.log10(v) <= hi), tens = all.filter(v => Math.log10(v) % 1 === 0); return tens.length > 2 ? tens : all; };
const strip = (groups, title, unit, log = false) => {
  const T = log ? v => Math.log10(Math.max(v, 1e-4)) : v => v, all = groups.flatMap(g => [...g.points.map(p => p.v), ...(g.points.length && g.limit > 0 ? [g.limit] : [])].map(T));
  if (!all.length) return el("p.soft", {}, "Nothing to show here.");
  let lo = Math.min(...all), hi = Math.max(...all); const pad = Math.max((hi - lo) * 0.06, 0.1);
  lo = Math.max(lo >= 0 && !log ? 0 : -Infinity, lo - pad); hi += pad;
  const at = scale(lo, hi), x = v => at(T(v)), marks = log ? logTicks(lo, hi) : ticks(lo, hi), lines = () => marks.map(v => el("em", { style: { left: x(v) + "%" } }));
  return el("div.rows", {}, el("div.axis", {}, el("span", {}, title), el("div.ticks", { "aria-hidden": "true" }, marks.map(v => el("span", { style: { left: x(v) + "%" } }, String(v).replace("-", "−")))), el("span")), groups.map(g => {
    const kept = g.points.filter(p => !p.out), m = kept.length ? median(kept.map(p => p.v)) : null;
    return [g.head, el("div.row", { style: { "--k": g.colour } }, el("div", {}, el("b", {}, g.title), el("small", {}, g.note, g.flag && el("span.flag", {}, " · " + g.flag))),
      el("div.track", {}, lines(), g.limit !== undefined && T(g.limit) >= lo && T(g.limit) <= hi && el("span.stop", { style: { left: x(g.limit) + "%" } }), m !== null && el("span.med", { style: { left: x(m) + "%" } }), [...g.points].sort((a, b) => a.v - b.v).map((p, k) => el("span.pt" + (p.out ? ".open" : p.flag ? ".flagged" : ""), {
        style: { left: x(p.v) + "%" }, tabindex: k ? -1 : 0, role: "img", "aria-label": `${p.name}: ${short(p.v)} ${unit}${p.out ? ", excluded: " + p.out : p.flag ? ", flagged: " + p.flag : ""}`, onkeydown: e => { const to = e.key === "ArrowRight" ? e.currentTarget.nextElementSibling : e.key === "ArrowLeft" ? e.currentTarget.previousElementSibling : null; if (to?.classList.contains("pt")) { e.preventDefault(); to.focus(); } },
        ...Object.fromEntries(["pointerenter", "focus", "click"].map(e => ["on" + e, ev => { const b = ev.currentTarget.getBoundingClientRect(); hint(b.x + 6, b.y, el("b", {}, `${short(p.v)} ${unit}`), p.name, p.out ? el("div", {}, "Excluded: " + p.out) : p.flag ? el("div", {}, "Flagged: " + p.flag) : ""); }])),
        onpointerleave: unhint, onblur: unhint }))),
      el("div.num", {}, m === null ? "" : `median ${short(m, 1)}`))];
  }));
};

/* ---------- canvas scatter with nearest-point reading ---------- */
let paper = null;
const css = v => { const s = el("i", { style: { color: v, display: "none" } }); (paper || document.body).append(s); const c = getComputedStyle(s).color; s.remove(); return c; };
const scatter = ({ height, draw, points, onread, pad = [10, 12, 40, 46], domain, labels, square }) => {
  const canvas = el("canvas", { role: "img", "aria-label": labels.aria }), g = canvas.getContext("2d");
  let W = 0, H = 0, at = null;
  const tall = w => square ? Math.min(w, 560) : height(w);
  const paint = () => {
    W = canvas.clientWidth; if (!W) return;
    H = tall(W); const r = Math.min(devicePixelRatio || 1, 3);
    canvas.style.height = H + "px"; canvas.width = W * r; canvas.height = H * r; g.setTransform(r, 0, 0, r, 0, 0); drawOn(g, W, H);
  };
  const drawOn = (g, W, H) => {
    const [x0, x1, y0, y1] = domain, [t, rr, b, l] = pad;
    const X = v => l + (W - l - rr) * (v - x0) / (x1 - x0), Y = v => H - b - (H - t - b) * (v - y0) / (y1 - y0); if (!paper) at = [X, Y];
    g.clearRect(0, 0, W, H); g.font = "13px system-ui,sans-serif"; g.lineWidth = 1;
    if (!labels.bare) {
      const line = css("var(--line)"), ax = css("var(--axis)"), soft = css("var(--soft)");
      g.fillStyle = soft; g.textAlign = "center";
      for (const v of ticks(x0, x1)) { g.strokeStyle = v === 0 ? ax : line; g.beginPath(); g.moveTo(X(v), t); g.lineTo(X(v), H - b); g.stroke(); g.fillText(String(v).replace("-", "−"), X(v), H - b + 17); }
      g.textAlign = "right";
      for (const v of ticks(y0, y1)) { g.strokeStyle = v === 0 ? ax : line; g.beginPath(); g.moveTo(l, Y(v)); g.lineTo(W - rr, Y(v)); g.stroke(); g.fillText(String(v).replace("-", "−"), l - 7, Y(v) + 4); }
      g.textAlign = "center"; g.fillText(labels.x, (l + W - rr) / 2, H - 5);
      g.save(); g.translate(12, (t + H - b) / 2); g.rotate(-Math.PI / 2); g.fillText(labels.y, 0, 0); g.restore();
    }
    draw(g, X, Y, W, H);
  };
  const read = e => {
    if (!at || !onread) return; const [X, Y] = at, b = canvas.getBoundingClientRect(), mx = e.clientX - b.x, my = e.clientY - b.y;
    let best = null, d = 24 * 24;
    for (const p of points()) { const q = (X(p[0]) - mx) ** 2 + (Y(p[1]) - my) ** 2; if (q < d) { d = q; best = p; } }
    best ? hint(b.x + X(best[0]), b.y + Y(best[1]), ...onread(best)) : unhint();
  };
  canvas.addEventListener("click", read);
  canvas.addEventListener("pointermove", e => e.pointerType === "mouse" && read(e));
  const seen = new ResizeObserver(() => { if (canvas.clientWidth !== W) paint(); }); seen.observe(canvas);
  new MutationObserver(paint).observe(document.documentElement, { attributes: true, attributeFilter: ["data-look"] });
  return Object.assign(canvas, { drawOn, tall, repaint: () => { if (W) paint(); } });
};
/* Many round dots of one colour. On screen each is a stamp of a drawn circle, which is quick for tens of thousands. A saved figure writes them as shapes. */
const dots = (g, places, r) => { if (g.dots) return g.dots(places, r); const k = 2 * g.getTransform().a, half = Math.ceil(r * k) + 1, stamp = Object.assign(document.createElement("canvas"), { width: 2 * half, height: 2 * half }), s = stamp.getContext("2d"), w = half / k;
  s.fillStyle = g.fillStyle; s.beginPath(); s.arc(half, half, r * k, 0, 7); s.fill(); for (const [x, y] of places) g.drawImage(stamp, x - w, y - w, 2 * w, 2 * w); };
/* Dots of several colours, painted in small mixed batches so that no colour lies on top of all others. `list` is already in random order. */
const mixed = (g, list, r, colour, at) => { const size = Math.max(200, Math.ceil(list.length / 60)); for (let i = 0; i < list.length; i += size) { const by = new Map(); for (const p of list.slice(i, i + size)) { const c = colour(p); if (!by.has(c)) by.set(c, []); by.get(c).push(at(p)); } for (const [c, own] of by) { g.fillStyle = c; dots(g, own, r); } } };
const dot = (g, x, y, r) => { g.beginPath(); g.arc(x, y, r, 0, 7); g.fill(); };
/* How the reader wants plots to look. Kept in this browser. */
const LOOK = store.get("look", { genes: [], auto: 12, dot: 1, up: "#ec4647", down: "#6a4ce2", high: "", span: 3, lines: true, names: true, open: false, wide: 0, foot: true }), look = (k, v) => { LOOK[k] = v; store.set("look", LOOK); };
/* Writes names beside their points. Those the reader asked for always appear, with a line to the point if they had to move; the others only where there is room. */
const label = (g, W, H, wanted, extra) => { g.font = "600 13px system-ui,sans-serif"; g.textAlign = "left"; g.lineJoin = "round"; const used = wanted.map(([, x, y]) => [x - 5, y - 5, x + 5, y + 5]), ink = css("var(--ink)"), back = css("var(--bg)");
  const hits = b => used.some(u => b[0] < u[2] && b[2] > u[0] && b[1] < u[3] && b[3] > u[1]), box = (x, y, w, dx, dy) => { const left = Math.max(2, Math.min(W - w - 4, dx < 0 ? x + dx - w : x + dx)), low = Math.max(14, Math.min(H - 4, y + dy)); return [left, low - 13, left + w, low + 3]; };
  const write = (name, b) => { used.push(b); g.lineWidth = 3; g.strokeStyle = back; g.strokeText(name, b[0], b[3] - 3); g.fillStyle = ink; g.fillText(name, b[0], b[3] - 3); };
  for (const [name, x, y] of wanted) { const w = g.measureText(name).width; let b = null; for (const far of [9, 20, 34, 50, 70, 95]) { for (const [dx, dy] of [[1, 0], [-1, 0], [0.7, -0.8], [-0.7, -0.8], [0.7, 0.8], [-0.7, 0.8]]) { const t = box(x, y, w, dx * far, dy * far + 4); if (!hits(t)) { b = t; break; } } if (b) break; }
    b ||= box(x, y, w, 9, 4); const cx = Math.max(b[0], Math.min(b[2], x)), cy = Math.max(b[1] + 2, Math.min(b[3], y)); if (Math.hypot(cx - x, cy - y) > 12) { g.lineWidth = 1; g.strokeStyle = ink; g.beginPath(); g.moveTo(x, y); g.lineTo(cx, cy); g.stroke(); } write(name, b); }
  for (const [name, x, y] of extra) { const w = g.measureText(name).width, b = [[6, x + w + 10 < W], [-6, x - w - 6 > 50]].filter(o => o[1]).map(o => box(x, y, w, o[0], 4)).find(t => !hits(t)); if (b) write(name, b); } };
const ring = (g, x, y, fill) => { g.fillStyle = fill; g.beginPath(); g.arc(x, y, 5 * Math.sqrt(LOOK.dot), 0, 7); g.fill(); g.lineWidth = 2; g.strokeStyle = css("var(--ink)"); g.stroke(); };
/* Controls for the look of a plot. `again` paints it anew. */
const tool = { number: (id, text, key, step, again, most) => el("label", { for: id }, text, el("input", { id, type: "number", min: 0, max: most, step, value: LOOK[key], inputmode: "decimal", onchange: e => { const v = parseFloat(e.target.value); if (v >= 0) { look(key, Math.min(v, most)); again(); } } })),
  tick: (id, text, key, again) => el("label.tick", { for: id }, el("input", { id, type: "checkbox", checked: LOOK[key], onchange: e => { look(key, e.target.checked); again(); } }), text),
  tone: (id, text, key, again, usual) => el("label", { for: id }, text, el("input", { id, type: "color", value: LOOK[key] || usual, oninput: e => { look(key, e.target.value); again(); } })),
  genes: (id, again, has) => { const said = el("p.flag", { role: "status" }), box = el("input", { id, type: "search", value: LOOK.genes.join(" "), placeholder: "SOX2 PAX6 JUN", autocapitalize: "characters", spellcheck: "false" });
    const tell = say => { const no = LOOK.genes.filter(n => !has(find(n))); said.textContent = say + (no.length ? `Not in this plot: ${no.join(", ")}.` : ""); }, set = () => { const { found, say } = understand(box.value.split(/[\s,;]+/).filter(Boolean)); look("genes", found.map(i => genes[i])); tell(say); again(); };
    box.addEventListener("change", set); tell(""); return Object.assign(el("div.wide.own", {}, el("label", { for: id }, "Genes to label", box), said), { add: i => { const n = genes[i]; look("genes", LOOK.genes.includes(n) ? LOOK.genes.filter(x => x !== n) : [...LOOK.genes, n]); box.value = LOOK.genes.join(" "); tell(""); again(); } }); } };
const labelLink = (box, i) => el("button.link", { type: "button", onclick: () => { box.add(i); unhint(); } }, LOOK.genes.includes(genes[i]) ? "Remove the label" : "Label it");
const geneLink = i => el("a", { href: "#gene-" + slug(genes[i]) }, "Open " + genes[i]);

/* ---------- figures as files ---------- */
/* Any host: a plain download. On the preview host, where pages cannot start one, the viewer is asked instead. */
const saveFile = async (filename, file) => { if (window.previewHost?.use) { const save = await window.previewHost.use("downloads"); if (!save) throw 0; await save.save({ filename, data: file }); }
  else { const url = URL.createObjectURL(file); el("a", { href: url, download: filename }).click(); setTimeout(() => URL.revokeObjectURL(url), 2e4); } };
/* A picture of an SVG as PNG, three times its size, or less where that is too much for a phone. */
const toPng = svg => new Promise((done, fail) => { const url = URL.createObjectURL(new Blob([svg], { type: "image/svg+xml" })), img = new Image(); img.onerror = () => { URL.revokeObjectURL(url); fail(new Error("picture")); };
  img.onload = () => { const w = img.naturalWidth, h = img.naturalHeight, k = Math.min(3, Math.sqrt(16e6 / (w * h))), c = Object.assign(document.createElement("canvas"), { width: Math.round(w * k), height: Math.round(h * k) }); c.getContext("2d").drawImage(img, 0, 0, c.width, c.height); URL.revokeObjectURL(url); c.toBlob(b => b ? done(b) : fail(new Error("picture")), "image/png"); }; img.src = url; });
const WIDTHS = [[0, "Automatic"], [420, "One column, large text"], [640, "Medium"], [940, "Wide"], [1300, "Very wide, small text"]];
/* Shows the nodes, with controls for their look and two ways to save them. The file says what it is, where it comes from and when it was built.
   A first node of the form { tools: [...] } adds controls of its own. */
const figure = (title, source, ...nodes) => { const tools = nodes[0]?.tools ? nodes.shift().tools : [], box = el("div.fig", {}, nodes), said = el("span.note", { role: "status" }); let name = title;
  const foot = () => LOOK.foot ? [source && `Data: ${source}`, `${A.title}${A.version ? `, version ${A.version}` : ""}, ${A.built}${A.made_by ? `. ${credit()}` : ""}. For research only.`, A.private_build && "Private preview, not for sharing."].filter(Boolean) : [];
  const within = (host, make) => { paper = host; try { return make(); } finally { paper = null; } };
  const save = kind => async () => { said.textContent = " Preparing"; try { const svg = Figure.make([...box.childNodes], name, foot(), within, +LOOK.wide); await saveFile((name || title).replace(/[^\w-]+/g, "_").slice(0, 80) + "." + kind, kind === "svg" ? new Blob([svg], { type: "image/svg+xml" }) : await toPng(svg)); said.textContent = ""; } catch (e) { console.error(e); said.textContent = " The file could not be saved."; } };
  return [box, el("details.tools", { open: LOOK.open, ontoggle: e => look("open", e.target.open) }, el("summary", {}, "Adjust and save"), tools.length ? el("div.bar", {}, tools) : null,
    el("div.bar", {}, el("label.wide", {}, "Title in the file", el("input", { type: "text", value: title, oninput: e => { name = e.target.value.trim(); } })), el("label", {}, "Size of the file", el("select", { onchange: e => look("wide", +e.target.value) }, WIDTHS.map(([v, t]) => el("option", { value: v, selected: v === LOOK.wide }, t)))), el("label.tick", {}, el("input", { type: "checkbox", checked: LOOK.foot, onchange: e => look("foot", e.target.checked) }), "Source at the bottom")),
    el("div.bar", {}, el("button", { type: "button", onclick: save("svg") }, "Save as SVG"), el("button", { type: "button", onclick: save("png") }, "Save as PNG"), said))]; };
/* Where a dataset was retrieved from, in one line, for every place that shows its data. */
const origin = d => el("p.note.origin", {}, "Data: ", d.record && d.access !== "private" ? el("a", { href: d.record }, `${d.repository.name}, ${d.source}`) : `${d.repository ? d.repository.name + ", " : ""}${d.source}${d.access === "private" ? " (record not open yet)" : ""}`, paperOf(d) && [". Paper: ", el("a", { href: d.url }, d.study && d.study !== d.source ? d.study : "open it")], ".");
const from = d => `${d.title}, ${d.source}`, paperOf = d => d.url && d.paper_licence !== "no paper" ? d.url : null;

/* ---------- shared controls ---------- */
const number = (id, label, value, step, set) => el("label", { for: id }, label, el("input", { id, type: "number", min: 0, step, value, inputmode: "decimal", onchange: e => { const v = parseFloat(e.target.value); if (v >= 0) set(v); } }));
const choice = (id, label, options, value, set, cls = "") => el("label" + cls, { for: id }, label,
  el("select", { id, onchange: e => set(e.target.value) }, options.map(([v, t, group]) => el("option", { value: v, selected: String(v) === String(value) }, t))));
const chip = (text, on, set, key) => el("button", { type: "button", "aria-pressed": String(on), onclick: set }, key && el("span.key", { style: { "--k": key } }), text);
const quality = redraw => el("div.chips", { role: "group", "aria-label": "Samples used" },
  VERSIONS.map(([, words], k) => chip(words, S.strict === !!k, () => { S.strict = !!k; redraw(); })));
const copy = (text, make, id) => el("button", { type: "button", id, onclick: async e => { const b = e.currentTarget, words = make(); try { await navigator.clipboard.writeText(words); b.textContent = "Copied"; }
  catch { b.textContent = "Select and copy below"; const old = b.parentNode.querySelector("textarea.copied"), box = el("textarea.copied", { rows: 4, readonly: true, "aria-label": "Text to copy" }); box.value = words; old ? old.replaceWith(box) : b.parentNode.append(box); box.select(); } setTimeout(() => { b.textContent = text; }, 1800); } }, text);
const limits = list => list?.length ? el("ul.limits", {}, list.map(l => el("li", {}, l))) : null;

/* Which models are shown: on the gene page and in the table of several genes. */
const models = redraw => el("div.bar", {}, el("div.chips", { role: "group", "aria-label": "Perturbed gene" }, [["KMT2D", "KMT2D mutated"], ["KDM6A", "KDM6A mutated"], ["UTY", "UTY knockout (related gene)"], ["KDM6B", "KDM6B knockout, with or without KDM6A (related gene)"]].filter(([k]) => A.contrasts.some(c => lost(c) === k)).map(([k, t]) =>
      chip(t.replace(k, cased(k)), S.show.includes(k), () => { S.show = S.show.includes(k) ? S.show.filter(v => v !== k) : [...S.show, k]; store.set("show", S.show); redraw(); }, `var(--${k})`)),
      chip("Tested comparisons only", S.rep, () => { S.rep = !S.rep; redraw(); })));

/* ---------- gene page ---------- */
const forest = (shard, redraw, name) => {
  const facts = Evidence.gene(A, name, shard, S), { shown, absent, single } = facts;
  /* The axis follows the estimates, not the widest interval, so one noisy dataset cannot flatten the rest. */
  const reach = Math.min(8, Math.max(1, ...shown.map(({ r }) => Math.abs(r[1] / 1000) * 1.15), ...(shown.length ? [median(shown.map(({ r }) => (Math.abs(r[1]) + 1.96 * (r[2] || 0)) / 1000)) * 1.3] : [])));
  const x = scale(-reach, reach);
  return el("section", {},
    el("p.lead", {}, Evidence.sentence(facts)), Evidence.origins(facts) && el("p", {}, Evidence.origins(facts)), Evidence.brief(A, facts).map(m => el("p", {}, m)),
    models(redraw),
    el("div.bar", {}, quality(redraw), number("fdr", "FDR threshold", S.fdr, 0.01, v => { S.fdr = v; store.set("fdr", v); redraw(); })),
    el("div.legend.note", {}, el("span", {}, el("i.key", { style: { "--k": "var(--ink)" } }), "log2 fold change, 95% confidence interval"), el("span", {}, el("i.key.open", { style: { "--k": "var(--ink)" } }), "not tested: no replicates"), el("span", {}, el("i.cutKey"), "interval beyond the axis")),
    agreement(facts, name), el("h2#comparisons", {}, "Differential expression by comparison"),
    [shown.filter(o => o.tested), single].map((part, k) => { if (!part.length) return null; const rows = figure(`${name}, ${k ? "comparisons without replication" : "differential expression, replicated comparisons"}`, "", el("div.rows", {}, axis(-reach, reach, "log2 fold change, mutant vs control"),
      bySystem(part).map(([system, list]) => [el("div.group", {}, el("h3", {}, system)),
        list.map(({ c, r, tested }) => { const v = r[1] / 1000, se = r[2] === null ? null : r[2] / 1000, out = Math.abs(v) > reach;
          const sure = tested && r[4] !== null && r[4] < S.fdr;
          return el("a.row" + (sure ? ".sure" : ""), { href: "#result-" + slug(c.id), style: { "--k": colour(c) }, onclick: () => { S.gene = name; }, "aria-label": `${c.title}. ${versus(c)}. Log2 fold change ${fc(v)}${se === null ? "" : `, 95% CI ${fc(v - 1.96 * se)} to ${fc(v + 1.96 * se)}`}. ${!tested ? "Not tested" : r[4] === null ? "No FDR" : "FDR " + pv(r[4])}.${flags(c) ? ` ${flags(c)}.` : ""}${c.warning ? " QC note: " + c.warning + "." : ""}` },
            el("div", {}, el("b", {}, c.title + Evidence.marked(c, name)), el("small", {}, versus(c), se !== null && el("span.iv", {}, `95% CI ${fc(v - 1.96 * se)} to ${fc(v + 1.96 * se)}`), flags(c) && el("span.iv", {}, flags(c)), c.warning && el("span.iv", {}, "QC note: " + c.warning))),
            el("div.track", {}, grid(-reach, reach), se !== null && el("i" + (v - 1.96 * se < -reach ? ".cutl" : "") + (v + 1.96 * se > reach ? ".cutr" : ""), { style: { left: x(v - 1.96 * se) + "%", width: x(v + 1.96 * se) - x(v - 1.96 * se) + "%" } }), el("span" + (tested ? "" : ".open") + (out ? ".edge" : ""), { style: { left: x(v) + "%" } })),
            el("div.num", {}, fc(v), el("br"), sure ? el("b.yes", {}, "FDR " + pv(r[4])) : el("span.soft", {}, !tested ? "not tested" : r[4] === null ? "p " + pv(r[3]) : "FDR " + pv(r[4])))); })]))); return k ? el("details", { open: S.open, ontoggle: e => { S.open = e.target.open; } }, el("summary", {}, `${count(part.length, "comparison")} not tested: fold change only`), rows) : rows; }),
    shown.length ? null : el("p.soft", {}, "No result for this gene in the selected comparisons."),
    absent.length ? el("p.note", {}, `Below the expression filter in: ${absent.map(o => o.c.title).join("; ")}.`) : null,
    el("p.note", {}, "Select a row for its volcano plot."));
};
const sampleStrip = (d, values) => {
  const s = d.samples, by = new Map();
  s.id.forEach((id, i) => { const part = [s.cell_type?.[i], s.stage?.[i] !== s.cell_type?.[i] && s.stage?.[i] !== "NA" && s.stage?.[i] !== "primary culture" ? s.stage?.[i] : ""].filter(Boolean).join(", "), key = part + "|" + s.genotype[i];
    if (!by.has(key)) by.set(key, { title: part, geno: s.genotype[i], cond: s.condition[i], points: [] });
    if (S.strict && flagOf(d, i)) return; by.get(key).points.push({ v: values[i] / 100, name: `${id}${s.donor ? ", " + s.donor[i] : ""}`, out: s.excluded?.[i] === "true" ? s.reason?.[i] : "", flag: flagOf(d, i) }); });
  const rows = [...by.values()].filter(g => g.points.length), kind = g => /KMT2D/i.test(g) ? "var(--KMT2D)" : /KDM6B/i.test(g) ? "var(--KDM6B)" : /UTY/i.test(g) ? "var(--UTY)" : /KDM6A/i.test(g) ? "var(--KDM6A)" : "var(--ctl)";
  return strip(rows.sort((a, b) => a.title.localeCompare(b.title, "en", { numeric: true }) || (a.cond === "control" ? -1 : 1)).map(g => ({ title: nice(g.title), note: `${g.cond === "control" ? "control" : nice(g.geno)}, ${count(g.points.length, "sample")}`, colour: g.cond === "control" ? "var(--ctl)" : kind(g.geno), points: g.points })), "Expression, log2 CPM", "log2 CPM");
};
const classStrip = (d, values) => {
  const s = d.samples, at = new Map(s.id.map((id, i) => [id, i])), by = new Map();
  d.profile_columns.forEach(([lib, cls, n], j) => { const i = at.get(lib); if (s.treatment && !["none", ""].includes(s.treatment[i]) || S.strict && flagOf(d, i)) return;
    for (const side of ["control", "case"]) { const k = cls + "|" + side; if (!by.has(k)) by.set(k, { cls, side, points: [] }); }
    by.get(cls + "|" + s.condition[i])?.points.push({ v: values[j] / 100, name: `${lib}, ${n.toLocaleString("en")} cells`, flag: flagOf(d, i) }); });
  return strip([...by.values()].filter(g => g.points.length).sort((a, b) => a.cls.localeCompare(b.cls) || (a.side === "control" ? -1 : 1)).map(g => ({ title: cellName(g.cls), note: `${g.side === "case" ? mutant(d) : "control"}, ${count(g.points.length, "library", "libraries")}`, colour: g.side === "case" ? "var(--KMT2D)" : "var(--ctl)", points: g.points })), "Expression, log2 CPM", "log2 CPM");
};
/* Runs once, when its place on the page comes near. */
const later = make => { const box = el("div.later", {}, el("p.soft", {}, "Loading the UMAP")), watch = new IntersectionObserver(async ([e]) => { if (!e.isIntersecting) return; watch.disconnect(); try { fill(box, await make()); } catch { fill(box, el("p.flag", {}, "The UMAP did not load. Reload to try again.")); } }, { rootMargin: "600px" }); watch.observe(box); return box; };
const mapAt = { id: null };
/* In which datasets there are expression values, for the text version of the page. */
const expressed = (shard, name) => { const list = slot => A.datasets.filter(d => shard[slot]?.[d.id]).map(d => d.source), e = list("e"), s = list("s"); return e.length || s.length ? `Expression values of ${name} are on the page, without a test: ${[e.length && `by sample in ${e.join(", ")}`, s.length && `by cell type (pseudobulk) in ${s.join(", ")}`].filter(Boolean).join("; ")}.` : ""; };
const spotSection = async i => { const have = A.datasets.filter(d => d.cells_by_gene), box = el("div"), draw = async () => { mapAt.id = id; fill(box, origin(data(id)), hasFlag(data(id)) && el("div.bar", {}, quality(draw)), await painted(id, [i], "")); }; let id = (have.find(d => d.id === (askedSet("map", have) ?? store.get("map-set"))) || have[0]).id; await draw();
  return [el("div.bar", {}, choice("map-set", "Dataset", have.map(d => [d.id, `${d.title} (${d.source})`]), id, v => { id = v; store.set("map-set", v); draw(); }, ".wide")), box]; };
/* One row per system that shares no donor and no line with another. Nothing is averaged across systems. */
const agreement = ({ systems: parts }, name) => {
  if (!parts.length) return null;
  const reach = Math.max(0.5, ...parts.map(s => s.reach)) * 1.08, x = scale(-reach, reach);
  return [el("h2#repeats", {}, "Consistency across systems"), parts.map(s => { const { gene, list: systems } = s;
    return [el("p", {}, el("b", {}, `${cased(gene)} mutated: `), Evidence.agree(s)),
      figure(`${name} in each system, ${cased(gene)} mutated`, "", el("div.rows", {}, axis(-reach, reach, "log2 fold change, mutant vs control"), systems.map(([system, l]) => { const v = l.map(o => o.r[1] / 1000), lo = Math.min(...v), hi = Math.max(...v);
        return el("div.row", { style: { "--k": `var(--${gene})` } }, el("div", {}, el("b", {}, system), el("small", {}, count(l.length, "comparison"))), el("div.track", {}, grid(-reach, reach), l.length > 1 && el("i.span", { style: { left: x(lo) + "%", width: x(hi) - x(lo) + "%" } }), l.map((o, k) => el("span.pt" + (o.tested ? "" : ".open"), { style: { left: x(v[k]) + "%" }, onclick: e => hint(e.clientX, e.clientY, el("b", {}, o.c.title), `log2 fold change ${fc(v[k])}`) }))), el("div.num", {}, l.length > 1 ? `${fc(lo)} to ${fc(hi)}` : fc(lo))); })))]; }),
    el("p.note", {}, "One dot per comparison. Open: not tested. Dashed line: range of comparisons that " + kinship() + ".")]; };
const genePage = async i => {
  const shard = (await get(`${base()}gene/${i % A.shards}.json.gz`))[i], name = genes[i], at = {}; Object.assign(mapAt, { id: null });
  view = () => [...(A.contrasts.length ? Evidence.geneState(S) : []), ["bulk", at["bulk-set"]], ["cell", at["cell-set"]], ["map", mapAt.id]];
  if (A.contrasts.length) view.text = () => Evidence.text(A, Evidence.gene(A, name, shard, S), viewLink(), [expressed(shard, name)].filter(Boolean));
  const hold = el("div"), again = [], draw = () => { const y = scrollY; again.forEach(f => f()); fill(hold, A.contrasts.length ? forest(shard, draw, name) : el("p.lead", {}, "No tested comparison here. Expression by cell type is below.")); scrollTo(0, y); }; draw();
  const pick = (all, slot, render, id) => { const have = all.filter(d => shard[slot][d.id]); if (!have.length) return el("p.soft", {}, "Not measured.");
    const box = el("div"), show = v => { const d = data(v); store.set(id, v); at[id] = v; fill(box, origin(d), figure(`${name} expression by ${slot === "e" ? "sample" : "cell type (pseudobulk)"}`, from(d), render(d, shard[slot][v]))); }, first = have.find(d => d.id === (askedSet(id.split("-")[0], have) ?? store.get(id))) || have[0]; show(first.id); if (have.some(hasFlag)) again.push(() => show(at[id]));
    return [el("div.bar", {}, choice(id, "Dataset", have.map(d => [d.id, `${d.title} (${d.source})`]), first.id, show, ".wide")), box]; };
  return [el("h1", {}, name),
    el("p.note", {}, A.links_to && [`${A.links_to.name} ortholog: `, shard.o ? shard.o.map((g, k) => [k ? ", " : "", el("a", { to: cross(A.links_to.key, "gene-" + slug(g)) }, g)]) : "none in this atlas", ". "], "External: ", A.organism === "Mus musculus" ? el("a", { href: "https://www.informatics.jax.org/quicksearch/summary?queryType=exactPhrase&query=" + encodeURIComponent(name) }, "MGI") : [el("a", { href: "https://www.genecards.org/cgi-bin/carddisp.pl?gene=" + encodeURIComponent(name) }, "GeneCards"), ", ", el("a", { href: "https://gtexportal.org/home/gene/" + encodeURIComponent(name) }, "GTEx")], ", ", el("a", { href: "https://pubmed.ncbi.nlm.nih.gov/?term=" + encodeURIComponent(name + " AND Kabuki syndrome") }, "PubMed with Kabuki syndrome")),
    el("div.jump", { role: "group", "aria-label": "On this page" }, [A.contrasts.length && ["repeats", "Consistency"], A.contrasts.length && ["comparisons", "Differential expression"], A.datasets.some(d => d.kind === "bulk") && ["samples", "Expression by sample"], A.datasets.some(d => d.profile_columns) && ["classes", "Expression by cell type"], A.datasets.some(d => d.cells_by_gene) && ["map", "UMAP"]].filter(Boolean).map(([k, w]) => el("button", { type: "button", onclick: () => { const to = $("#" + k); to?.scrollIntoView({ block: "start" }); } }, w))),
    hold,
    A.datasets.some(d => d.kind === "bulk") && [el("h2#samples", {}, "Expression by sample"), el("p.note", {}, "One dot per sample. Bar: median. Open: excluded. Ringed: flagged by quality control."), pick(A.datasets.filter(d => d.kind === "bulk"), "e", sampleStrip, "bulk-set")],
    A.datasets.some(d => d.profile_columns) && [el("h2#classes", {}, "Expression by cell type (pseudobulk)"), el("p.note", {}, `One dot per untreated library with at least ${A.min_cells} cells of the type. Ringed: flagged by quality control. Not tested.`), pick(A.datasets.filter(d => d.profile_columns), "s", classStrip, "cell-set"),
      A.datasets.some(d => d.cells_by_gene) && [el("h2#map", {}, "Expression on the UMAP"), later(() => spotSection(i))]]];
};

/* ---------- one gene on a cell map ---------- */
const mix = (a, b, t) => { const p = c => c.match(/[\d.]+/g).slice(0, 3).map(Number), x = p(a), y = p(b); return `rgb(${x.map((v, i) => Math.round(v + (y[i] - v) * t)).join()})`; };
/* The frame of a map: as wide as the cells reach, and no higher. */
const frame = (m, pad = 6) => { let lo = 1, hi = 0; for (const y of m.y) { if (y < lo) lo = y; if (y > hi) hi = y; } const a = 1 - hi - 0.02, b = 1 - lo + 0.02; return { pad: [pad, pad, pad, pad], domain: [-0.01, 1.01, a, b], height: w => (w - 2 * pad) * (b - a) / 1.02 + 2 * pad }; };
/* The cells of a map by group, control and mutant. A group without cells at this stage is left out. */
const groups = (d, m, stage) => ["control", "case"].map(cond => { const s = d.samples, own = m.mixed.filter(j => !(S.strict && flagOf(d, m.l[j])) && s.condition[m.l[j]] === cond && (!stage || s.stage[m.l[j]] === stage));
  return { cond, own, name: cond === "control" ? "Control" : mutant(d), libs: new Set(own.map(j => m.l[j])).size, pts: own.map(j => [m.x[j], 1 - m.y[j], j]) }; }).filter(g => g.own.length);
/* One map, its cells in an order that belongs to no library, so that none is always painted on top. */
const mapOf = async id => { const m = await get(`${base()}cells/${id}.json.gz`); if (!m.mixed && m.x) { m.x = m.x.map(v => v / m.grid); m.y = m.y.map(v => v / m.grid); m.mixed = m.x.map((_, j) => j); let seed = 1; for (let j = m.mixed.length - 1; j > 0; j--) { seed = seed * 48271 % 2147483647; const k = seed % (j + 1); [m.mixed[j], m.mixed[k]] = [m.mixed[k], m.mixed[j]]; } } return m; };
/* Radius of a cell: smaller where there are more of them. */
const speck = (W, n) => Math.max(0.8, Math.min(2.6, W / 560 * (n > 20000 ? 1 : n > 8000 ? 1.25 : 1.8))) * Math.sqrt(LOOK.dot);
/* Eight colours can be told apart. With more classes the smallest share one dark grey, and have maps of their own. */
const classTone = m => { const K = m.classes, size = k => m.sizes.reduce((a, r) => a + r[k], 0), toned = K.map((_, k) => k).filter(k => K[k] !== "unclear").sort((a, b) => size(b) - size(a)).slice(0, 8).sort((a, b) => a - b); return k => `var(--c${K[k] === "unclear" ? 8 : toned.includes(k) ? toned.indexOf(k) : 9})`; };
const everyCell = (m, g, tone, only = null) => { const names = classNames(m); return scatter({ ...frame(m), points: () => g.pts, labels: { bare: true, aria: `UMAP coloured by cell type, ${g.name}. Cell type proportions are listed on the single-cell RNA-seq page.` }, onread: p => [el("b", {}, cellName(m.classes[m.c[p[2]]])), m.libraries[m.l[p[2]]]],
  draw: (c, X, Y, W) => { const w = speck(W, g.own.length), shade = m.classes.map((_, k) => css(tone(k))), rest = css("var(--c8)"); const at = p => [X(p[0]), Y(p[1])], on = p => only === null || only === m.c[p[2]]; if (only !== null) { c.fillStyle = rest; c.globalAlpha = 0.5; dots(c, g.pts.filter(p => !on(p)).map(at), w); } c.globalAlpha = 0.9; mixed(c, g.pts.filter(on), w, p => shade[m.c[p[2]]], at);
    c.globalAlpha = 1; if (LOOK.names) writeNames(c, X, Y, names.filter(n => only === null || only === n[4])); } }); };
/* Every cell coloured by one gene. Cells with more of it are painted last, so they are never hidden. */
const byGene = (m, g, i, { top, shade }) => { const names = classNames(m), piles = Array.from({ length: m.genes.steps + 1 }, () => []); for (const p of g.pts) piles[shade[p[2]]].push(p); const seen = g.pts.length - piles[0].length;
  return el("div", {}, el("h3", {}, `${genes[i]}, ${g.name.toLowerCase().replace(/kmt2d|kdm6a|kdm6b|uty/g, w => cased(w.toUpperCase()))}`), el("small.soft", {}, `detected in ${g.pts.length ? (100 * seen / g.pts.length).toFixed(seen / g.pts.length < 0.1 ? 1 : 0) : 0}% of ${count(g.pts.length, "cell")}`),
    scatter({ ...frame(m), points: () => g.pts, labels: { bare: true, aria: `${genes[i]} in each cell, ${g.name}: detected in ${seen} of ${g.pts.length}` },
      onread: p => { const k = shade[p[2]]; return [el("b", {}, k ? `${genes[i]}: about ${(k / m.genes.steps * top).toFixed(1)}` : `${genes[i]}: not detected`), `${cellName(m.classes[m.c[p[2]]])}, ${m.libraries[m.l[p[2]]]}`]; },
      draw: (c, X, Y, W) => { const w = speck(W, g.pts.length), r = [0, 1, 2].map(v => css(`var(--r${v})`)), high = LOOK.high && css(LOOK.high); piles.forEach((pile, k) => { const t = k / m.genes.steps; c.fillStyle = !k ? r[0] : high ? mix(r[0], high, 0.15 + 0.85 * t) : t < 0.5 ? mix(r[0], r[1], t * 2) : mix(r[1], r[2], t * 2 - 1); dots(c, pile.map(p => [X(p[0]), Y(p[1])]), w); }); if (LOOK.names) writeNames(c, X, Y, names); } }),
    el("div.legend.note", {}, el("span", {}, "0", el(LOOK.high ? "i.ramp.own" : "i.ramp", { style: { "--high": LOOK.high || "transparent" } }), `${top.toFixed(1)} or more`))); };
const painted = async (id, list, stage) => { const d = data(id), m = await mapOf(id), found = await Promise.all(list.map(i => inCells(id, m, i))), have = list.map((i, k) => [i, found[k]]).filter(o => o[1]), none = list.filter((_, k) => !found[k]), absent = none.length ? el("p.soft", {}, `Detected in fewer than 0.5% of the cells shown: ${none.map(i => genes[i]).join(", ")}.`) : null;
  if (!have.length) return absent; const sides = groups(d, m, stage), tone = classTone(m), box = el("div"), again = () => box.querySelectorAll("canvas").forEach(c => c.repaint());
  const draw = () => fill(box, absent, figure(`${have.map(([i]) => genes[i]).join(", ")} expression per cell`, from(d), { tools: [tool.number("map-dot", "Dot size", "dot", 0.25, again, 4), tool.tone("map-high", "Colour of high expression", "high", draw, "#0e3d7e"), tool.tick("map-names", "Cell type labels", "names", again)] },
    el("div.two.even.maps", {}, have.flatMap(([i, v]) => sides.map(g => byGene(m, g, i, v))))),
    el("p.note", {}, "Colour: ln(1 + counts per 10,000)."));
  draw(); return box; };

/* ---------- several genes at once ---------- */
/* The two pages that take a list of genes share the list and these links. */
const TOOLS = [["list", "Fold changes"], ["heatmap", "Sample heatmap"]];
const tools = now => el("div.jump", { role: "group", "aria-label": "Multi-gene analysis" }, TOOLS.filter(([k]) => A.contrasts.length || k === "heatmap").map(([k, t]) => el("a.tab", { href: "#" + k, "aria-current": k === now ? "page" : null }, t)));
const examples = () => (A.examples || []).map(find).filter(i => i !== null);
const sets = () => ({ Examples: (A.examples || []).join(" "), ...SETS });
/* Genes of the address, else those chosen earlier in this visit, else the first list of the page. */
const own = {}, front = () => get(`${base()}front.json.gz`);
const chosenGenes = (rest, most, first) => { const asked = rest ? rest.split("---") : null, absent = asked ? asked.filter(s => linked(s) < 0) : []; if (absent.length && !note) note = understand(absent).say;
  const wanted = asked ? asked.map(linked).filter(i => i >= 0) : own[section] || first, picked = [...new Set(wanted)].slice(0, most); if (asked && picked.length) own[section] = picked; return picked; };
/* The form above the plots: type genes, or take a ready list. */
const geneForm = (kind, picked, most, extra = {}) => {
  const open = names => { const { found, say } = understand(names); fill(said, say, found.length > most ? `Only the first ${most} genes are shown.` : "");
    if (found.length) { note = said.textContent; followed = true; location.hash = here(kind + "-" + found.slice(0, most).map(i => slug(genes[i])).join("---")); } };
  const said = el("p.flag", { role: "status" }, note), text = el("textarea", { id: "names", rows: 2, spellcheck: "false", autocapitalize: "characters" }); note = ""; text.value = picked.map(i => genes[i]).join(" ");
  return [el("form", { onsubmit: e => { e.preventDefault(); open(text.value.split(/[\s,;]+/).filter(Boolean)); } }, el("label", { for: "names" }, `Gene symbols, up to ${most}`), text, el("div.bar", {}, el("button", {}, "Show these genes"), el("div.chips", {}, Object.entries({ ...extra, ...sets() }).filter(([, v]) => v).map(([k, v]) => el("button", { type: "button", onclick: () => open(v.split(" ")) }, k))))), said]; };
const SETS = { "Neural progenitors": "SOX2 PAX6 NES HES1 HES5 FOXG1 EMX2", "Neural crest": "SOX10 TFAP2A FOXD3 SOX9 SNAI2 ZEB2 TWIST1", "Immediate early genes": "JUN FOS FOSB EGR1 IER2 ATF3" }, MOST = 20;
const listPage = async rest => {
  const picked = chosenGenes(rest, MOST, examples()), shards = await Promise.all(picked.map(i => get(`${base()}gene/${i % A.shards}.json.gz`)));
  const box = el("div"), draw = () => {
    const rows = A.contrasts.map((c, n) => ({ c, n })).filter(o => (!S.rep || tested(o.c)) && S.show.includes(lost(o.c))).map(o => ({ ...o, r: picked.map((i, j) => S.strict && shards[j][i].a.find(r => r[0] === o.n) || shards[j][i].r.find(r => r[0] === o.n)) })).filter(o => o.r.some(Boolean));
    const hit = r => r && r[4] !== null && r[4] < S.fdr, tally = j => { const k = rows.filter(o => o.r[j] && o.r[j][4] !== null); return [k.filter(o => hit(o.r[j]) && o.r[j][1] > 0).length, k.filter(o => hit(o.r[j]) && o.r[j][1] < 0).length, k.length]; };
    let last = "";
    fill(box, models(draw), el("div.bar", {}, quality(draw), number("list-fdr", "FDR threshold", S.fdr, 0.01, v => { S.fdr = v; store.set("fdr", v); draw(); })),
      el("div.legend.note", {}, el("span", {}, el("i.swatch", { style: { "--h": "var(--down)" } }), "lower in mutant"), el("span", {}, el("i.swatch", { style: { "--h": "var(--up)" } }), "higher in mutant"), el("span", {}, el("i.swatch.hit"), `FDR < ${S.fdr}`)),
      figure("Log2 fold changes by gene and comparison", "", el("div.scroll.heat", { tabindex: 0, role: "region", "aria-label": "Fold changes, scrolls sideways" }, el("table", {},
        el("thead", {}, el("tr", {}, el("th", {}, "Gene"), picked.map(i => el("th", {}, el("a", { href: "#gene-" + slug(genes[i]) }, genes[i])))),
          el("tr", {}, el("th", {}, "Upregulated, downregulated, tested"), picked.map((_, j) => el("th", {}, tally(j).join(" · "))))),
        el("tbody", {}, rows.map(({ c, r }) => { const head = c.system !== last && el("tr.sys", {}, el("th", { colspan: picked.length + 1 }, el("span", {}, c.system))); last = c.system;
          return [head, el("tr", {}, el("th", { scope: "row" }, el("a", { href: "#result-" + slug(c.id) }, c.title), el("small", {}, tested(c) ? versus(c) : "not replicated, not tested", flags(c) && `, ${flags(c)}`)),
            r.map((x, j) => x ? el("td" + (hit(x) ? ".hit" : ""), { style: { "--h": x[1] > 0 ? "var(--up)" : "var(--down)", "--s": Math.min(60, Math.abs(x[1]) / 1000 * 30).toFixed(0) + "%" }, title: x[4] === null ? "no FDR" : "FDR " + pv(x[4]) }, fc(x[1] / 1000) + Evidence.marked(c, genes[picked[j]])) : el("td.soft", {}, "–")))]; }))))),
      el("div.bar", {}, copy("Copy this table", () => [["comparison", ...picked.flatMap(i => [genes[i] + " log2FC", genes[i] + " FDR"])], ...rows.map(({ c, r }) => [c.title, ...r.flatMap(x => x ? [x[1] / 1000, x[4] ?? ""] : ["", ""])])].map(l => l.join("\t")).join("\n"))),
      el("p.note", {}, "Rows under one heading belong to one system. Dash: below the expression filter. †: the mutated gene itself."));
  };
  view = () => Evidence.geneState(S);
  if (picked.length) draw();
  return [el("h1", {}, "Multi-gene comparison"), tools("list"), el("p.lead", {}, "Log2 fold changes, mutant vs control, in every comparison."), geneForm("list", picked, MOST), box];
};
let note = "";

/* ---------- heatmap of all samples ---------- */
const GENES = 50, HEAT = { way: store.get("heat-way", "control"), set: "all" };
const genoOf = (g, control) => control ? "ctl" : /KDM6B/i.test(g) ? "KDM6B" : /UTY/i.test(g) ? "UTY" : /KMT2D/i.test(g) ? "KMT2D" : "KDM6A";
/* Samples in the order of the plot: by study, then cell type and stage, controls first. A sample is set against the controls of its own study with the same
   cell type, stage and treatment, and of the same batch where that batch has at least two. */
const SHORT = [[/induced pluripotent stem cell/i, "iPSC"], [/embryonic stem cell/i, "hESC"], [/immortalised mesenchymal stem cell, immortalised/i, "MSC line"], [/mesenchymal stem cell/i, "MSC"], [/neural crest stem cell/i, "NCSC"], [/differentiated neural progenitor, differentiated/i, "differentiated NPC"], [/neural progenitor cell|neuronal progenitor/i, "NPC"], [/^NPC, NPC/, "NPC"], [/peripheral blood mononuclear cell/i, "PBMC"], [/lymphoblastoid cell line/i, "lymphoblastoid line"], [/^hNeuronMat/, "neuron"], [/^hNeurosphere/, "neurosphere"], [/NGN2 neuron \((neurobasal\+?) medium\)/, "NGN2, $1"], [/Cortical Neuron/, "cortical neuron"], [/immune cells of the pancreatic lymph node/, "pancreatic LN"], [/CD45-positive cells of the heart/, "heart CD45+"], [/hippocampus, mixed cells/, "hippocampus"], [/, undifferentiated$/, ""]];
const brief = text => SHORT.reduce((t, [a, b]) => t.replace(a, b), text);
const heatColumns = (set = HEAT.set) => A.datasets.filter(d => d.kind === "bulk" && (set === "all" || d.id === set)).flatMap(d => { const s = d.samples, own = s.id.map((_, i) => i).filter(i => s.excluded?.[i] !== "true" && !(S.strict && flagOf(d, i)));
  const like = i => [s.contrast_group?.[i] || s.cell_type[i], s.treatment?.[i] || ""].join("|"), groups = new Map(); own.forEach(i => { const k = like(i); if (!groups.has(k)) groups.set(k, []); groups.get(k).push(i); });
  return [...groups.entries()].flatMap(([k, l]) => { const ctl = l.filter(i => s.condition[i] === "control"), rank = i => s.condition[i] === "control" ? 0 : 1;
    const part = [s.cell_type[l[0]], [s.stage?.[l[0]], s.treatment?.[l[0]]].filter(v => v && !["NA", "none", "primary culture", s.cell_type[l[0]]].includes(v)).join(", ")].filter(Boolean).join(", ");
    return l.sort((a, b) => rank(a) - rank(b) || s.genotype[a].localeCompare(s.genotype[b])).map(i => { const near = s.batch ? ctl.filter(j => s.batch[j] === s.batch[i]) : ctl;
      return { d, i, key: d.id + "|" + k, part: brief(nice(part)), ref: near.length > 1 ? near : ctl, geno: genoOf(s.genotype[i], s.condition[i] === "control"), flag: flagOf(d, i) }; }); }); });
/* log2 CPM of a sample, as it is or minus the mean of its controls. `levels[r]` holds the values of gene r by dataset. */
const heatValues = (levels, rel) => { const cpm = (r, c, i = c.i) => { const v = levels[r]?.[c.d.id]?.[i]; return v === null || v === undefined ? null : v / 100; }, means = new Map();
  const mean = (r, c) => { const k = `${r}|${c.d.id}|${c.ref.join()}`; if (!means.has(k)) { const l = c.ref.map(i => cpm(r, c, i)).filter(v => v !== null); means.set(k, l.length ? l.reduce((a, b) => a + b, 0) / l.length : null); } return means.get(k); };
  return { cpm, value: (r, c) => { const v = cpm(r, c); if (v === null || !rel) return v; const m = mean(r, c); return m === null ? null : v - m; } }; };
const shade = v => { const t = Math.round(Math.min(1, Math.abs(v) / (LOOK.span || 1)) * 24) / 24; return mix(css("var(--mid)"), css(v < 0 ? LOOK.down : LOOK.up), t); };
const heatCanvas = ({ cols, picked, value, tone, aria }) => {
  const canvas = el("canvas", { role: "img", "aria-label": aria }), g = canvas.getContext("2d"), STUDIES = new Set(cols.map(c => c.d.id)).size, HEAD = STUDIES > 6 ? 228 : STUDIES > 1 ? 130 : 24, PART = new Set(cols.map(c => c.key)).size > 1 ? 130 : 24, MARK = 24, TOP = HEAD + PART + MARK, ROW = heatRow(picked.length); let W = 0, at = [];
  const gaps = cols.reduce((n, c, k) => n + (!k ? 0 : c.d !== cols[k - 1].d ? 8 : c.key !== cols[k - 1].key ? 2 : 0), 0), tall = () => TOP + picked.length * ROW + 2;
  const fit = (g, text, most) => { if (g.measureText(text).width <= most) return text; while (text.length > 3 && g.measureText(text + "…").width > most) text = text.slice(0, -1); return text.trimEnd() + "…"; };
  const drawOn = (g, W) => { const u = (W - gaps) / cols.length, left = []; let x = 0; cols.forEach((c, k) => { if (k) x += c.d !== cols[k - 1].d ? 8 : c.key !== cols[k - 1].key ? 2 : 0; left.push(x); x += u; }); if (!paper) at = left;
    g.clearRect(0, 0, W, tall()); const ink = css("var(--ink)"), soft = css("var(--soft)"), bg = css("var(--bg)"), line = css("var(--axis)"), tones = new Map();
    const spans = f => { const out = []; cols.forEach((c, k) => { const v = f(c); if (!k || v !== f(cols[k - 1])) out.push([k, k]); else out.at(-1)[1] = k; }); return out.map(([a, b]) => [cols[a], left[a], left[b] + u]); };
    const name = (text, a, b, low, most, size, fill) => { g.fillStyle = fill; g.font = `${size > 11.5 ? 600 : 400} ${size}px system-ui,sans-serif`; const mid = (a + b) / 2; if (b - a < size * 0.95) return; if (g.measureText(text).width <= b - a) { g.textAlign = "center"; g.fillText(text, mid, low - 4); return; }
      g.textAlign = "left"; g.save(); g.translate(mid + size * 0.34, low - 4); g.rotate(-Math.PI / 2); g.fillText(fit(g, text, most), 0, 0); g.restore(); };
    for (const [c, a, b] of spans(c => c.d.id)) { name(c.d.study || c.d.source, a, b, HEAD - 4, HEAD - 12, 12, ink); g.fillStyle = line; g.fillRect(a, HEAD - 4, b - a, 1.5); }
    for (const [c, a, b] of spans(c => c.key)) name(c.part, a, b, HEAD + PART, PART - 8, 11, soft);
    for (const k of ["ctl", "KMT2D", "KDM6A", "UTY", "KDM6B"]) { const fill = css(`var(--${k})`); cols.forEach((c, j) => { if (c.geno !== k) return; g.fillStyle = fill; g.fillRect(left[j], HEAD + PART, u + 0.3, 9); }); }
    cols.forEach((c, j) => { if (c.flag) { g.fillStyle = ink; g.fillRect(left[j], HEAD + PART + 12, Math.max(u, 1), 7); } });
    picked.forEach((_, r) => cols.forEach((c, j) => { const v = value(r, c), k = v === null ? "none" : tone(v); if (!tones.has(k)) tones.set(k, []); tones.get(k).push([j, r]); }));
    for (const [k, list] of tones) { g.fillStyle = k === "none" ? css("var(--c8)") : k; for (const [j, r] of list) g.fillRect(left[j], TOP + r * ROW, u + 0.3, ROW - 1); }
    g.fillStyle = bg; cols.forEach((c, k) => { if (k && c.key !== cols[k - 1].key) { const w = c.d !== cols[k - 1].d ? 8 : 2; g.fillRect(left[k] - w, HEAD + PART, w, tall() - HEAD - PART); } }); };
  const paint = () => { W = canvas.clientWidth; if (!W) return; const H = tall(), r = Math.min(devicePixelRatio || 1, 3); canvas.style.height = H + "px"; canvas.width = W * r; canvas.height = H * r; g.setTransform(r, 0, 0, r, 0, 0); drawOn(g, W); };
  const read = e => { const b = canvas.getBoundingClientRect(), x = e.clientX - b.x, r = Math.floor((e.clientY - b.y - TOP) / ROW), u = (W - gaps) / cols.length, j = at.findIndex(a => x >= a && x <= a + u); if (j < 0 || e.clientY - b.y < HEAD + PART || r >= picked.length) return unhint();
    const c = cols[j], s = c.d.samples, v = r < 0 ? null : value(r, c); hint(e.clientX, e.clientY - 4, r < 0 ? "" : el("b", {}, `${genes[picked[r]]}: ${v === null ? "no value" : (HEAT.way === "control" ? fc(v) : v.toFixed(1)) + (HEAT.way === "control" ? " vs controls" : " log2 CPM")}`), `${s.id[c.i]}, ${c.geno === "ctl" ? "control" : nice(s.genotype[c.i])}`, el("div", {}, c.part), el("div", {}, c.d.study || c.d.source), c.flag ? el("div", {}, "Flagged: " + c.flag) : ""); };
  canvas.addEventListener("click", read); canvas.addEventListener("pointermove", e => e.pointerType === "mouse" && read(e)); canvas.addEventListener("pointerleave", unhint);
  new ResizeObserver(() => { if (canvas.clientWidth !== W) paint(); }).observe(canvas); new MutationObserver(paint).observe(document.documentElement, { attributes: true, attributeFilter: ["data-look"] });
  canvas.style.minWidth = Math.round(gaps + cols.length * 2.9) + "px"; return Object.assign(canvas, { drawOn, tall, top: TOP, repaint: () => { if (W) paint(); } }); };
const heatRow = n => n > 30 ? 16 : 22;
const heatPage = async rest => {
  const F = await front(), top = [...F.top.up, ...F.top.down], first = top.length >= 5 ? top : examples(), picked = chosenGenes(rest, GENES, first), signed = top.length >= 5 && String(picked) === String(top);
  const levels = await Promise.all(picked.map(async i => F.e[i] || (await get(`${base()}gene/${i % A.shards}.json.gz`))[i].e)), sources = A.datasets.filter(d => d.kind === "bulk"), box = el("div");
  HEAT.set = askedSet("set", sources) ?? "all"; if (["control", "cpm"].includes(asked("values"))) HEAT.way = asked("values");
  view = () => [["values", HEAT.way], ["set", HEAT.set === "all" ? null : HEAT.set], ["samples", S.strict ? "unflagged" : "all"]];
  const draw = () => { const cols = heatColumns(), rel = HEAT.way === "control", { cpm, value } = heatValues(levels, rel);
    const top = rel ? 0 : Math.max(1, ...picked.flatMap((_, r) => cols.map(c => cpm(r, c) ?? 0))), steps = t => Math.round(t * 24) / 24;
    const tone = v => { if (rel) return shade(v); const t = steps(v / top), r = [0, 1, 2].map(k => css(`var(--r${k})`)); return t < 0.5 ? mix(r[0], r[1], t * 2) : mix(r[1], r[2], t * 2 - 1); };
    const shades = new Map(), toned = v => { const k = rel ? Math.sign(v) * steps(Math.min(1, Math.abs(v) / (LOOK.span || 1))) : steps(v / top); if (!shades.has(k)) shades.set(k, tone(v)); return shades.get(k); };
    const plot = heatCanvas({ cols, picked, value, tone: toned, aria: `Heatmap of ${picked.map(i => genes[i]).join(", ")} in ${cols.length} samples. The values can be copied as a table.` }), paintOn = plot.drawOn; plot.drawOn = (...a) => { shades.clear(); paintOn(...a); };
    const kinds = ["ctl", "KMT2D", "KDM6A", "UTY", "KDM6B"].filter(k => cols.some(c => c.geno === k)), words = { ctl: "control", KMT2D: `${cased("KMT2D")} mutated`, KDM6A: `${cased("KDM6A")} mutated`, UTY: "UTY knockout, with or without KDM6A", KDM6B: "KDM6B knockout, with or without KDM6A" };
    const chosen = HEAT.set === "all" ? null : data(HEAT.set), alone = cols.some(c => !c.ref.length);
    fill(box, el("div.bar", {}, el("div.chips", { role: "group", "aria-label": "Values" }, [["control", "Relative to controls"], ["cpm", "Log2 CPM"]].map(([k, t]) => chip(t, HEAT.way === k, () => { HEAT.way = k; store.set("heat-way", k); draw(); }))), sources.some(hasFlag) && quality(draw),
        choice("heat-set", "Studies", [["all", "All studies"], ...sources.map(d => [d.id, `${d.title} (${d.source})`])], HEAT.set, v => { HEAT.set = v; draw(); }, ".wide")), chosen && origin(chosen),
      figure(signed ? "Top genes signature, expression by sample" : `Expression by sample: ${picked.length > 8 ? count(picked.length, "gene") : picked.map(i => genes[i]).join(", ")}`, chosen ? from(chosen) : "", { tools: rel ? [tool.number("heat-span", "Colour limit, log2", "span", 0.5, draw, 10), tool.tone("heat-up", "Higher", "up", plot.repaint), tool.tone("heat-down", "Lower", "down", plot.repaint)] : [] },
        el("div.legend.note", {}, rel ? el("span", {}, `−${LOOK.span}`, el("i.ramp.both", { style: { "--low": LOOK.down, "--high": LOOK.up } }), `+${LOOK.span} log2`) : el("span", {}, "0", el("i.ramp"), `${top.toFixed(1)} log2 CPM`), kinds.map(k => el("span", {}, el("i.key", { style: { "--k": `var(--${k})` } }), words[k])), cols.some(c => c.flag) && el("span", {}, el("i.key.square"), "flagged by quality control"), el("span", {}, el("i.key.square", { style: { background: "var(--c8)" } }), rel && alone ? "no matching control, or not measured" : "not measured")),
        el("div.heatbox", {}, el("div.names", { style: { "padding-top": plot.top + "px", "--row": heatRow(picked.length) + "px" } }, picked.map(i => el("a", { href: "#gene-" + slug(genes[i]) }, genes[i]))), el("div.scroll", { tabindex: 0, role: "region", "aria-label": "Heatmap, scrolls sideways" }, plot))),
      el("div.bar", {}, copy("Copy the values", () => [["", ...cols.map(c => c.d.samples.id[c.i])], ["study", ...cols.map(c => c.d.source)], ["cell type, stage", ...cols.map(c => c.part)], ["genotype", ...cols.map(c => c.d.samples.genotype[c.i])], ["flagged", ...cols.map(c => c.flag ? "yes" : "no")], ...picked.map((i, r) => [genes[i], ...cols.map(c => { const v = value(r, c); return v === null ? "" : v.toFixed(2); })])].map(l => l.join("\t")).join("\n"))),
      el("p.note", {}, rel ? "Each sample minus the mean of its matching controls: same study, cell type, stage and treatment, and same batch where possible. Not a test." : "Values are not comparable between studies.", ` ${count(cols.length, "sample")}. Single-cell data: counts summed per library.`)); };
  if (picked.length) draw();
  return [el("h1", {}, "Sample heatmap"), tools("heatmap"), el("p.lead", {}, "Expression of chosen genes in every sample."), geneForm("heatmap", picked, GENES, { "Top genes": first === top ? top.map(i => genes[i]).join(" ") : "" }),
    signed && el("p.note", {}, `Top genes: the ${F.top.up.length} higher and ${F.top.down.length} lower in mutants (FDR < 0.05) in the most systems, ${F.top.fewest} or more of ${F.top.systems}. Mutated and sex-linked genes are left out. They were selected from these same data, so the heatmap is not independent evidence.`), box];
};

/* ---------- home ---------- */
const RESEARCH = "For research only. Not a diagnostic test: the data give no information about an individual, their health or a treatment.";
const credit = () => A.made_by ? `Reanalysis and portal by ${A.made_by}` : "";
const people = () => A.made_by ? [el("p", {}, credit() + "."), A.contact && el("p", {}, "Contact: ", A.contact.includes("@") ? el("a", { href: "mailto:" + A.contact }, A.contact) : A.contact)] : A.private_build ? el("p.flag", {}, "To add before release: who made this atlas, and an address for questions.") : null;
/* A small picture without axes that opens the page it shows. */
const vignette = (to, title, text, draw) => { const canvas = el("canvas", { "aria-hidden": "true" }), g = canvas.getContext("2d");
  const paint = () => { const W = canvas.clientWidth, H = canvas.clientHeight, r = Math.min(devicePixelRatio || 1, 3); if (!W) return; canvas.width = W * r; canvas.height = H * r; g.setTransform(r, 0, 0, r, 0, 0); g.clearRect(0, 0, W, H); draw(g, W, H); };
  new ResizeObserver(paint).observe(canvas); new MutationObserver(paint).observe(document.documentElement, { attributes: true, attributeFilter: ["data-look"] });
  return el("a", { href: "#" + to }, canvas, el("b", {}, title), el("small", {}, text)); };
const vignettes = F => { const C = F.volcano && A.contrasts[F.volcano.n], M = F.map, V = F.volcano, genesUp = [...F.top.up, ...F.top.down];
  return el("div.vignettes", {},
    M && vignette("cells", "UMAP", data(M.dataset).study || data(M.dataset).source, (g, W, H) => { const xs = M.x.map(v => v / M.grid), ys = M.y.map(v => v / M.grid), lo = [Math.min(...xs), Math.min(...ys)], w = Math.max(...xs) - lo[0], h = Math.max(...ys) - lo[1], k = Math.min((W - 8) / w, (H - 8) / h), tone = classTone(M), shades = M.classes.map((_, i) => css(tone(i)));
      const at = j => [(W - w * k) / 2 + (xs[j] - lo[0]) * k, (H - h * k) / 2 + (ys[j] - lo[1]) * k]; mixed(g, xs.map((_, j) => j), Math.max(0.7, W / 340), j => shades[M.c[j]], at); }),
    V && vignette("result-" + slug(C.id), "Volcano plot", C.title, (g, W, H) => { const X = Math.max(1, quantileOf(V.l.map(Math.abs), 0.995)), Y = Math.max(1, quantileOf(V.p, 0.995)), at = j => [W / 2 + Math.max(-1, Math.min(1, V.l[j] / X)) * (W / 2 - 6), H - 5 - Math.min(1, V.p[j] / Y) * (H - 10)], all = V.l.map((_, j) => j), r = Math.max(0.8, W / 260);
      g.fillStyle = css("var(--c8)"); dots(g, all.slice(V.hits).map(at), r * 0.8); g.globalAlpha = 0.8; for (const up of [true, false]) { g.fillStyle = css(up ? LOOK.up : LOOK.down); dots(g, all.slice(0, V.hits).filter(j => V.l[j] > 0 === up).map(at), r); } g.globalAlpha = 1; }),
    genesUp.length >= 5 && vignette("heatmap", "Sample heatmap", "Top genes signature", (g, W, H) => { const cols = heatColumns("all"), { value } = heatValues(genesUp.map(i => F.e[i]), true), u = W / cols.length, v = H / genesUp.length, none = css("var(--c8)"), seen = new Map();
      genesUp.forEach((_, r) => cols.forEach((c, j) => { const x = value(r, c), k = x === null ? "none" : Math.sign(x) * Math.round(Math.min(1, Math.abs(x) / LOOK.span) * 24); if (!seen.has(k)) seen.set(k, x === null ? none : shade(x)); g.fillStyle = seen.get(k); g.fillRect(j * u, r * v, u + 0.4, v + 0.4); })); })); };
const quantileOf = (list, q) => [...list].sort((a, b) => a - b)[Math.floor((list.length - 1) * q)];
const home = async () => {
  const d = A.datasets, libraries = d.filter(judged).filter(x => metricsOf(x).length).reduce((n, x) => n + whole(x).id.length, 0);
  const mouse = A.organism === "Mus musculus", link = (to, text) => el("a", { href: "#" + to }, text);
  return [el("div.hero", {}, el("h1", {}, A.title), el("p.lead", {}, A.intro), el("div#search-here", {}),
      A.examples?.length ? el("div.often", {}, el("span.soft", {}, "Examples:"), A.examples.map(g => el("a", { href: "#gene-" + slug(g) }, g))) : null),
    vignettes(await front()),
    el("div.two.even.start", {}, el("div", {}, el("h2", {}, "About"),
        el("p", {}, mouse ? `Kabuki syndrome is a rare developmental disorder caused by pathogenic variants in KMT2D or KDM6A, which encode chromatin regulators. This section reanalyses public single-cell RNA-seq data from mice with Kmt2d or Kdm6a mutated or deleted.` : "Kabuki syndrome is a rare developmental disorder caused by pathogenic variants in KMT2D or KDM6A, which encode chromatin regulators. This atlas reanalyses public bulk and single-cell RNA-seq data from people with Kabuki syndrome and from human cell models."),
        el("p", {}, "Mutants are compared with the controls of their own study, so that a gene can be looked up across tissues and cell types."),
        el("div.facts", {}, [[new Set(d.map(x => x.source)).size, "studies"], [libraries, "samples and libraries"], [A.contrasts.length, "comparisons"]].filter(([n]) => n).map(([n, t]) => el("div", {}, el("b", {}, n.toLocaleString("en")), t)))),
      el("div", {}, el("h2", {}, "How to use"), el("ul.uses", {}, [
        [el("button.link", { type: "button", onclick: () => $("#gene-search").focus() }, "Search a gene"), "fold changes, expression by sample and cell type, UMAP."],
        A.contrasts.length && [link("list", "Multi-gene"), "fold changes or a heatmap of all samples for the genes you choose."],
        [link("datasets", "Datasets"), "sources, volcano plots, downloads."],
        [link("cells", "Single-cell RNA-seq"), "cell types and gene expression on UMAPs."],
        A.contrasts.length && [link("compare", "Intersections"), "differentially expressed genes shared by several comparisons."],
        A.enriched?.length && [link("enrichment", "Enrichment"), "gene set tests of one comparison, with an enrichment map."]].filter(Boolean).map(([a, b]) => el("li", {}, a, ": ", b))))),
    A.made_by ? el("p.note.credit", {}, credit() + ".") : null];
};

/* ---------- datasets ---------- */
const datasets = async () => [el("h1", {}, "Datasets"), 
  el("p", {}, el("a", { href: "#download" }, "Download the data")),
  ["bulk", "single_cell"].filter(kind => A.datasets.some(d => d.kind === kind)).map(kind => [el("h2", {}, kind === "bulk" ? "Bulk RNA-seq" : "Single-cell RNA-seq"), el("div.cards", {}, A.datasets.filter(d => d.kind === kind).map(d => {
    const n = A.contrasts.filter(c => c.dataset === d.id), rep = n.filter(c => c.replicated).length, all = whole(d), out = all.excluded?.filter(x => x === "true").length || 0;
    return el("a", { href: "#dataset-" + slug(d.id) }, el("span", {}, el("b", {}, d.title), el("small.soft", {}, `${d.source}${d.repository ? ", " + d.repository.name : ""}${d.access === "private" ? ", not public yet" : ""}`)),
      el("span", {}, d.summary, el("small.soft", { style: { display: "block" } }, `${count(all.id.length, kind === "bulk" ? "sample" : "library", kind === "bulk" ? "samples" : "libraries")}${[[out, "excluded"], [all.flagged?.filter(x => x === "true").length, "flagged"]].filter(x => x[0]).map(x => `, ${x[0]} ${x[1]}`).join("")}${n.length ? `. ${count(n.length, "comparison")}, ${rep ? rep + " tested" : "none tested"}` : ""}.`))); }))])];
const METRICS = [["cells", "Cells passing QC, thousands", 1e3, true, "thousand cells"], ["counts", "Library size, million counts", 1e6, true, "million counts"], ["genes", "Genes detected, thousands", 1e3, false, "thousand genes"], ["pct_mapped", "Mapping rate, %", 1, false, "% mapped"], ["pct_mito", "Mitochondrial fraction, %", 1, false, "% mitochondrial"]];
/* In a single-cell library, reads and genes are those of a median cell. */
const metricTitle = (m, kind) => kind !== "single_cell" ? m[1] : { counts: "Median counts per cell, thousands", genes: "Median genes detected per cell, thousands", pct_mito: "Median mitochondrial fraction per cell, %" }[m[0]] || m[1];
const metricOf = (key, kind) => { const m = METRICS.find(x => x[0] === key); return kind === "single_cell" && key === "counts" ? [m[0], m[1], 1e3, true, "thousand counts"] : m; };
const metricsOf = d => METRICS.filter(([k]) => d.samples[k]);
const judged = d => !!d.samples.excluded;
/* Why a sample is flagged: kept, but an outlier of its group. */
const flagOf = (d, i) => d.samples.flagged?.[i] === "true" ? d.samples.flag_reason?.[i] || "outlier" : "", hasFlag = d => !!d.samples.flagged?.includes("true"), flagKey = on => on && el("span", {}, el("i.key.flagged", { style: { "--k": "var(--c0)" } }), "flagged by quality control");
const isOut = (d, i) => d.samples.excluded?.[i] === "true";
const kindOf = (s, i) => [s.cell_type?.[i], ["NA", undefined].includes(s.stage?.[i]) ? "" : s.stage[i]].filter((v, j, a) => v && a.indexOf(v) === j).join(", ");
const noun = (d, n) => count(n, d.kind === "bulk" ? "sample" : "library", d.kind === "bulk" ? "samples" : "libraries");
const who = (d, i) => { const s = d.samples; return `${s.id[i]}, ${s.condition[i] === "control" ? "control" : nice(s.genotype[i])}`; }, named = (d, i) => who(d, i) + (flagOf(d, i) ? ` (flagged: ${flagOf(d, i)})` : "");
/* The groups the quality rule compared, as rows for a strip. */
const qualityRows = (d, key) => {
  const s = d.samples, [, , div] = metricOf(key, d.kind), by = new Map(), names = new Map();
  s.id.forEach((_, i) => { const g = s.quality_group?.[i] || kindOf(s, i); if (!by.has(g)) by.set(g, []); by.get(g).push(i); });
  const base = i => kindOf(s, i); for (const own of by.values()) names.set(base(own[0]), (names.get(base(own[0])) || 0) + 1);
  return [...by].map(([g, own]) => { const out = own.filter(i => isOut(d, i)).length, line = own.map(i => s["limit_" + key]?.[i]).find(v => v !== "" && v !== undefined && v !== null);
    return { title: base(own[0]), note: (names.get(base(own[0])) > 1 ? nice(g).replace(/:/g, ", ").replace(/, (sc)?RNA-seq/, "") + ". " : "") + noun(d, own.length) + (out ? `, ${out} excluded` : ""), flag: s.group_warning?.[own[0]] ? "QC note: " + s.group_warning[own[0]] : "", colour: "var(--c0)", limit: line === undefined ? undefined : line / div,
      points: own.filter(i => s[key][i] !== "").map(i => ({ v: s[key][i] / div, name: who(d, i), out: isOut(d, i) ? s.reason[i] : "", flag: flagOf(d, i) })) }; }).sort((a, b) => a.title.localeCompare(b.title, "en", { numeric: true }));
};
const REASON = { "low number of genes detected": ["genes"], "low mapping rate": ["pct_mapped"], "high mitochondrial fraction": ["pct_mito"], "low number of cells": ["cells"], "low library size": ["counts"], "below the minimum size": ["cells", "counts"] };
/* Samples that passed quality control but are in none of the comparisons. */
const unused = (d, own) => { const mine = own.filter(o => o.c.dataset === d.id); if (!mine.length || mine.some(o => !o.c.samples && !o.c.id.split("__")[3])) return null; const inUse = new Set(mine.flatMap(o => (o.c.samples || "").split(";"))), s = d.samples, left = s.id.map((_, i) => i).filter(i => ["control", "case"].includes(s.condition[i]) && s.excluded?.[i] !== "true" && !inUse.has(s.id[i]));
  return left.length ? el("details", {}, el("summary", {}, `Retained samples not used in a comparison (${left.length})`), el("p.note", {}, left.map(i => who(d, i)).join("; "))) : null; };
/* The value at which a sample of this group counts as an outlier. */
const limitOf = (d, r, key, i, div) => { const v = d.samples["limit_" + key]?.[i]; if (r === "below the minimum size") return key === "cells" ? ". Minimum: 200 cells" : ". Minimum: 0.5 million counts"; return v === "" || v === undefined || v === null ? "" : `. Threshold: ${short(v / div)}`; };
/* Every excluded or flagged sample, with the numbers behind the decision. */
const listed = (d, out) => { const s = d.samples;
  return el("ul.plain.out", {}, out.map(i => { const mates = s.id.map((_, j) => j).filter(j => s.quality_group?.[j] === s.quality_group?.[i] && !isOut(d, j));
    return el("li", {}, el("b", {}, who(d, i)), el("small.soft", {}, kindOf(s, i)), el("ul", {}, (isOut(d, i) ? s.reason[i] : flagOf(d, i)).split(", ").map(r => { const key = REASON[r].find(k => s[k]); if (!key) return el("li", {}, r[0].toUpperCase() + r.slice(1) + ", assessed in the single-cell dataset"); const [, , div, , unit] = metricOf(key, d.kind), rest = mates.map(j => s[key][j]).filter(v => v !== "").map(Number);
      return el("li", {}, `${r[0].toUpperCase() + r.slice(1)}: ${short(s[key][i] / div)}${unit[0] === "%" ? "" : " "}${unit}`, rest.length ? `, against ${short(median(rest) / div)} (median of ${rest.length} retained)` : ", no sample of its group was retained", limitOf(d, r, key, i, div)); }))); })); };
/* A dataset seen through all its libraries, including those that failed and have no expression profile. */
const withFailed = d => d.quality ? { ...d, samples: d.quality } : d;
const limitKey = (limited, failed, flagged) => el("div.legend.note", {}, el("span", {}, el("i.key", { style: { "--k": "var(--c0)" } }), "retained"), failed && el("span", {}, el("i.key.open", { style: { "--k": "var(--c0)" } }), "excluded"), flagKey(flagged), el("span", {}, el("i.lineKey.med"), "median of retained samples"), limited && el("span", {}, el("i.lineKey.stop"), "outlier threshold"));

/* ---------- map of samples ---------- */
const TRAITS = [["group", "Genotype group"], ["cell_type", "Cell type"], ["stage", "Stage"], ["donor", "Donor or cell line"], ["sex", "Sex"], ["batch", "Batch"], ["treatment", "Treatment"]];
const sampleMap = d => {
  const s = { ...d.samples, group: d.samples.condition.map((c, i) => c === "control" ? "control" : d.samples.genotype[i]) }, box = el("div"), again = () => box.querySelector("canvas").repaint(); let set = 0, trait = "", named = false;
  const draw = () => {
    const m = d.maps[set], inside = k => [...new Set(m.i.map(i => s[k]?.[i]).filter(v => v !== undefined && v !== ""))], can = TRAITS.filter(([k]) => inside(k).length > 1);
    if (!can.some(([k]) => k === trait)) trait = can.some(([k]) => k === "cell_type") ? "cell_type" : can[0]?.[0] || "group";
    const size = v => m.i.filter(i => s[trait][i] === v).length, values = inside(trait).sort((a, b) => trait === "group" ? (a === "control" ? -1 : b === "control" ? 1 : a.localeCompare(b)) : size(b) - size(a) || String(a).localeCompare(b));
    const taken = new Set(), byGene = new Map(values.map(v => { const first = v === "control" ? "var(--ctl)" : /UTY/i.test(v) && /KDM6A/i.test(v) ? "var(--c7)" : /UTY/i.test(v) ? "var(--UTY)" : /KDM6B/i.test(v) ? "var(--KDM6B)" : /KDM6A/i.test(v) ? "var(--KDM6A)" : "var(--KMT2D)", c = [first, "var(--c6)", "var(--c3)", "var(--c5)"].find(x => !taken.has(x)) || "var(--c8)"; taken.add(c); return [v, c]; }));
    const tone = v => trait === "group" ? byGene.get(v) : values.indexOf(v) < 8 ? `var(--c${values.indexOf(v)})` : "var(--c8)";
    const pts = m.i.map((i, j) => [m.x[j], m.y[j], i]), reach = k => { const a = pts.map(p => p[k]), lo = Math.min(...a), hi = Math.max(...a), pad = (hi - lo || 1) * 0.08; return [lo - pad, hi + pad]; };
    const text = v => nice(String(v));
    fill(box, el("div.bar", {}, d.maps.length > 1 && choice("map-of", "Samples", d.maps.map((o, k) => [k, `${o.name} (${o.i.length})`]), set, v => { set = +v; draw(); }, ".wide"), can.length > 1 && choice("map-by", "Colour by", can, trait, v => { trait = v; draw(); })),
      figure(`PCA, ${m.name}, coloured by ${TRAITS.find(([k]) => k === trait)[1].toLowerCase()}`, from(d), { tools: [tool.number("sample-dot", "Dot size", "dot", 0.25, () => again(), 4), el("label.tick", { for: "sample-names" }, el("input", { id: "sample-names", type: "checkbox", checked: named, onchange: e => { named = e.target.checked; again(); } }), "Sample labels")] }, el("div.legend.note", {}, values.slice(0, 8).map(v => el("span", {}, el("i.key", { style: { "--k": tone(v) } }), text(v))), values.length > 8 && el("span", {}, el("i.key", { style: { "--k": "var(--c8)" } }), `${values.length - 8} others`), pts.some(p => isOut(d, p[2])) && el("span", {}, el("i.key.open", { style: { "--k": "var(--ink)" } }), "excluded"), flagKey(pts.some(p => flagOf(d, p[2])))),
      scatter({ height: w => Math.min(w * 0.85, 480), domain: [...reach(0), ...reach(1)], points: () => pts, pad: [10, 12, 40, 50], labels: { x: `PC1 (${m.share[0]}% of variance)`, y: `PC2 (${m.share[1]}% of variance)`, aria: `Principal component analysis of ${m.i.length} samples` },
        onread: p => [el("b", {}, s.id[p[2]]), [kindOf(s, p[2]), s.condition[p[2]] === "control" ? "control" : nice(s.genotype[p[2]]), s.donor && nice(s.donor[p[2]])].filter(Boolean).join(", "), isOut(d, p[2]) ? el("div", {}, "Excluded: " + s.reason[p[2]]) : flagOf(d, p[2]) ? el("div", {}, "Flagged: " + flagOf(d, p[2])) : ""],
        draw: (g, X, Y) => { const back = css("var(--bg)"); for (const p of pts) { const c = css(tone(s[trait][p[2]])), out = isOut(d, p[2]); g.fillStyle = back; const r = Math.sqrt(LOOK.dot); dot(g, X(p[0]), Y(p[1]), 7.5 * r); g.fillStyle = g.strokeStyle = c; if (out) { g.lineWidth = 2.5; g.beginPath(); g.arc(X(p[0]), Y(p[1]), 4.5 * r, 0, 7); g.stroke(); } else { dot(g, X(p[0]), Y(p[1]), 5.5 * r); if (flagOf(d, p[2])) { g.lineWidth = 2; g.strokeStyle = css("var(--ink)"); g.beginPath(); g.arc(X(p[0]), Y(p[1]), 6.5 * r, 0, 7); g.stroke(); } } }
          if (named) return label(g, g.canvas.clientWidth, g.canvas.clientHeight, [], pts.map(p => [s.id[p[2]], X(p[0]) + 2, Y(p[1])]));
          if (values.length > 12 || values.length < 2 || trait === "group") return; g.font = "600 13px system-ui,sans-serif"; g.textAlign = "center"; g.lineWidth = 4; g.lineJoin = "round"; g.strokeStyle = back; g.fillStyle = css("var(--ink)"); const used = [], W = g.canvas.clientWidth;
          for (const v of values) { const own = pts.filter(p => s[trait][p[2]] === v && !isOut(d, p[2])); if (!own.length) continue; const w = g.measureText(text(v)).width / 2, cx = Math.min(W - w - 14, Math.max(52 + w, X(median(own.map(p => p[0]))))), cy = Math.max(20, Y(Math.max(...own.map(p => p[1]))) - 12); if (used.some(u => Math.abs(u[0] - cx) < u[2] + w && Math.abs(u[1] - cy) < 16)) continue; used.push([cx, cy, w]); g.strokeText(text(v), cx, cy); g.fillText(text(v), cx, cy); } } })),
      el("p.note", {}, `1,000 most variable genes, ${m.from} retained samples${m.from < m.i.length ? "; excluded samples projected" : ""}.`)); };
  draw(); return box;
};

/* ---------- sex markers ---------- */
const sexCheck = d => {
  const m = d.sex_markers, s = d.samples; if (!m || !s.sex) return null;
  const pts = s.id.map((_, i) => [m.xist[i], m.y[i], i]).filter(p => !isOut(d, p[2]) && s.sex[p[2]] !== "unknown"), hi = k => Math.max(4, ...pts.map(p => p[k])) + 0.6; if (!pts.length) return null;
  const odd = pts.filter(p => s.sex[p[2]] === "male" ? p[1] < 1 : p[1] > 1), tone = { female: "var(--c4)", male: "var(--c5)" };
  return [el("h3", {}, "Sex check"), el("p", {}, odd.length ? `${count(odd.length, "sample is", "samples are")} discordant with the annotated sex:  ${odd.map(p => `${s.id[p[2]]}, annotated ${s.sex[p[2]]}, ${s.sex[p[2]] === "male" ? "has no Y-linked expression" : "has low Y-linked expression"}`).join("; ")}.` : `Y-linked expression agrees with the annotated sex in all ${pts.length} retained samples.`),
    el("div.legend.note", {}, ["female", "male"].filter(v => pts.some(p => s.sex[p[2]] === v)).map(v => el("span", {}, el("i.key", { style: { "--k": tone[v] } }), "annotated " + v))),
    el("div.narrow", {}, figure("Sex check: XIST and Y-linked gene expression", from(d), scatter({ height: w => Math.min(w * 0.7, 320), domain: [-0.5, hi(0), -0.5, hi(1)], points: () => pts, labels: { x: "XIST, log2 CPM", y: "Y-linked genes, log2 CPM", aria: "XIST against Y chromosome genes in every sample" }, onread: p => [el("b", {}, s.id[p[2]]), `annotated ${s.sex[p[2]]}`],
      draw: (g, X, Y) => { for (const p of pts) { g.fillStyle = css("var(--bg)"); dot(g, X(p[0]), Y(p[1]), 7); g.fillStyle = css(tone[s.sex[p[2]]]); dot(g, X(p[0]), Y(p[1]), 5); } } })))];
};

/* ---------- cells of each library ---------- */
const cellQuality = d => {
  const q = d.cell_quality, s = d.samples, box = el("div"); if (!q) return null;
  const order = s.id.map((_, i) => i).filter(i => q.usable[i] !== null).sort((a, b) => kindOf(s, a).localeCompare(kindOf(s, b)) || (s.condition[a] === "control" ? -1 : 1) - (s.condition[b] === "control" ? -1 : 1)), name = i => s.id[i].replace(/^scRNA_seq_/, "").replace(/_RNA$/, ""), lab = i => el("div", {}, el("b", {}, name(i)), el("small", {}, `${s.condition[i] === "control" ? "control" : nice(s.genotype[i])}, ${kindOf(s, i)}`, isOut(d, i) ? el("span.flag", {}, " · excluded: " + s.reason[i]) : flagOf(d, i) && el("span.flag", {}, " · flagged: " + flagOf(d, i))));
  const M = { genes: ["Genes detected per cell", "min_genes"], counts: ["Counts per cell", "max_counts"], pct_mito: ["Mitochondrial fraction per cell, %", "max_pct_mito"] };
  const draw = key => { const log = key !== "pct_mito", T = v => log ? Math.log10(v) : v, at = (k, i) => T(q[`${key}_q${k}`][i]), lo = log ? Math.min(...order.map(i => at("05", i))) - 0.08 : 0, hi = Math.max(...order.map(i => at("95", i))) * (log ? 1 : 1.05) + (log ? 0.08 : 0), x = scale(lo, hi), marks = log ? logTicks(lo, hi) : ticks(lo, hi);
    fill(box, el("div.bar", {}, choice("cell-metric", "QC metric", Object.entries(M).map(([k, v]) => [k, v[0]]), key, draw, ".wide")),
      figure(M[key][0], from(d), el("div.rows", {}, el("div.axis", {}, el("span", {}, M[key][0]), el("div.ticks", { "aria-hidden": "true" }, marks.map(v => el("span", { style: { left: x(T(v)) + "%" } }, v.toLocaleString("en")))), el("span")),
        order.map(i => el("div.row", { style: { "--k": s.condition[i] === "control" ? "var(--ctl)" : "var(--KMT2D)" } }, lab(i), el("div.track", { role: "img", "aria-label": `median ${q[key + "_q50"][i]}` }, marks.map(v => el("em", { style: { left: x(T(v)) + "%" } })), el("i", { style: { left: x(at("05", i)) + "%", width: x(at("95", i)) - x(at("05", i)) + "%" } }), el("i.box", { style: { left: x(at("25", i)) + "%", width: x(at("75", i)) - x(at("25", i)) + "%" } }), el("span.med", { style: { left: x(at("50", i)) + "%" } })), el("div.num", {}, `median ${q[key + "_q50"][i].toLocaleString("en", { maximumFractionDigits: 1 })}`))))),
      el("p.note", {}, "Cells passing QC. Line: 5th to 95th percentile. Bar: interquartile range. Mark: median.")); };
  draw("genes");
  const parts = [["usable", "passing QC", "var(--c0)"], ["high_mito", "high mitochondrial fraction", "var(--c1)"], ["many_counts", "high counts (potential doublets)", "var(--c3)"], ["few_genes", "low number of genes", "var(--c8)"]];
  return [el("h3", {}, "Cell filtering by library"), el("p.note", {}, "Barcodes with at least 200 genes detected."),
    figure("Cell filtering by library", from(d), el("div.legend.note", {}, parts.map(([, t, c]) => el("span", {}, el("i.key", { style: { "--k": c } }), t))),
    el("div.rows", {}, order.map(i => el("div.row", {}, lab(i), el("div.stack", { role: "img", "aria-label": parts.map(([k, t]) => `${q[k][i]} ${t}`).join(", ") }, parts.map(([k, t, c]) => { const f = 100 * q[k][i] / q.measured[i]; return f > 0.4 ? el("i", { style: { "--k": c, width: f + "%" }, onpointerenter: e => { const b = e.currentTarget.getBoundingClientRect(); hint(b.x + b.width / 2, b.y, el("b", {}, `${f.toFixed(0)}% ${t}`), `${q[k][i].toLocaleString("en")} barcodes`); }, onpointerleave: unhint }) : null; })), el("div.num", {}, `${q.usable[i].toLocaleString("en")} cells`, q.doublets[i] !== null && el("span.soft", {}, el("br"), `${q.doublets[i].toLocaleString("en")} predicted doublets`)))))),
    el("h3", {}, "Per-cell QC metrics by library"), box];
};
const qualityPart = one => {
  const d = withFailed(one), have = metricsOf(d); if (!have.length && !d.maps?.length) return null; const s = d.samples, [out, marked] = [isOut, flagOf].map(f => s.id.map((_, i) => i).filter(i => f(d, i))), box = el("div");
  const show = key => { const m = metricOf(key, d.kind); fill(box, figure(metricTitle(m, d.kind), from(d), limitKey(!!s["limit_" + key], out.length > 0, hasFlag(d)), strip(qualityRows(d, key), metricTitle(m, d.kind), m[4], m[3]))); }; if (have.length) show(have[0][0]);
  const twin = !have.length && A.datasets.find(x => x !== one && x.source === d.source);
  return [el("h2", {}, "Quality control"), judged(d) ? el("p", {}, `${noun(d, s.id.length)}: ${out.length || "none"} excluded, ${marked.length || "none"} flagged. `, el("a", { href: "#quality" }, "Criteria")) : null, twin && el("p", {}, "Pseudobulk of the single-cell dataset. ", el("a", { href: "#dataset-" + slug(twin.id) }, "Quality control of the libraries")),
    have.length ? [el("div.bar", {}, choice("metric", "QC metric", have.map(m => [m[0], metricTitle(m, d.kind)]), have[0][0], show, ".wide")), box] : null,
    [["Flagged", marked], ["Excluded", out]].map(([word, list]) => list.length ? el("details", {}, el("summary", {}, `${word} samples and reasons (${list.length})`), listed(d, list)) : null),
    d.maps?.length ? [el("h3", {}, "Principal component analysis"), el("div.map", {}, sampleMap(one))] : null, sexCheck(one), cellQuality(d)];
};
const CRITERIA = [["Excluded", "fewer than 500,000 counts (bulk sample) or fewer than 200 cells passing QC (single-cell library)."],
  ["Flagged and retained", "a metric worse than the median of the group (same dataset, cell type and stage) by more than three robust standard deviations. The spread is that of the dataset, or that over all datasets if larger."],
  ["Metrics", "library size, genes detected, mapping rate and mitochondrial fraction for bulk samples; number of cells, median genes detected and median mitochondrial fraction for single-cell libraries."],
  ["QC note", "the median of the whole group is worse than that of the other groups."], ["Not used", "genotype and results."]];
const qualityPage = async () => {
  const sets = A.datasets.filter(d => judged(d) && metricsOf(d).length).map(withFailed), all = sets.flatMap(d => d.samples.id.map((_, i) => isOut(d, i))), out = all.filter(Boolean).length, marked = sets.reduce((n, d) => n + d.samples.id.filter((_, i) => flagOf(d, i)).length, 0), box = el("div"); const kinds = ["bulk", "single_cell"].filter(k => sets.some(d => d.kind === k)); let kind = kinds.find(k => slug(k) === asked("assay")) || kinds[0], key = METRICS.find(([k]) => slug(k) === asked("metric"))?.[0] || "counts"; view = () => [["assay", kind], ["metric", key]];
  const draw = () => { const own = sets.filter(d => d.kind === kind), can = METRICS.filter(([k]) => own.some(d => d.samples[k])); if (!can.some(([k]) => k === key)) key = can[0][0]; const m = metricOf(key, kind);
    fill(box, el("div.bar", {}, kinds.length > 1 && el("div.chips", { role: "group", "aria-label": "Assay" }, chip("Bulk RNA-seq", kind === "bulk", () => { kind = "bulk"; draw(); }), chip("Single-cell RNA-seq", kind === "single_cell", () => { kind = "single_cell"; draw(); })), choice("metric", "QC metric", can.map(x => [x[0], metricTitle(x, kind)]), key, v => { key = v; draw(); }, ".wide")), figure(`${metricTitle(m, kind)}, all datasets`, "", limitKey(own.some(d => d.samples["limit_" + key]), true, own.some(hasFlag)),
      strip(own.filter(d => d.samples[key]).flatMap(d => qualityRows(d, key).map((g, i) => ({ ...g, head: i ? null : el("div.group", {}, el("h3", {}, el("a", { href: "#dataset-" + slug(d.id) }, d.title)), el("small.soft", {}, d.source)) }))), metricTitle(m, kind), m[4], m[3])),
      own.some(d => !d.samples[key]) && el("p.note", {}, `Not available for ${own.filter(d => !d.samples[key]).map(d => d.title).join(" and ")}: only count tables were deposited.`)); };
  draw();
  return [el("h1", {}, "Quality control"), el("p.lead", {}, `Of ${all.length} bulk samples and single-cell libraries, ${out} are excluded and ${marked} are flagged and retained.`),
    el("h2", {}, "By dataset"), el("div.legend.note", {}, el("span", {}, el("i.key", { style: { "--k": "var(--c0)" } }), "retained"), el("span", {}, el("i.key", { style: { "--k": "var(--c3)" } }), "flagged and retained"), el("span", {}, el("i.key", { style: { "--k": "var(--c1)" } }), "excluded")),
    el("div.rows", {}, sets.map(d => { const n = d.samples.id.length, [o, f] = [isOut, flagOf].map(is => d.samples.id.filter((_, i) => is(d, i)).length), part = (k, c) => k ? el("i", { style: { "--k": `var(--${c})`, width: 100 * k / n + "%" } }) : null; return el("a.row", { href: "#dataset-" + slug(d.id) }, el("div", {}, el("b", {}, d.title), el("small", {}, d.source)), el("div.stack", { "aria-hidden": "true" }, part(n - o - f, "c0"), part(f, "c3"), part(o, "c1")), el("div.num", {}, noun(d, n), (f || o) > 0 && el("span.soft", {}, el("br"), [f && `${f} flagged`, o && `${o} excluded`].filter(Boolean).join(", ")))); })),
    el("h2", {}, "By sample"), box,
    el("h2", {}, "Criteria"), el("ul.limits", {}, CRITERIA.map(([k, x]) => el("li", {}, el("b", {}, k + ": "), x)))];
};
const datasetPage = async d => {
  const s = d.samples, own = A.contrasts.map((c, n) => ({ c, n })).filter(o => o.c.dataset === d.id), have = metricsOf(d);
  const cols = [["id", "Sample"], ["condition", "Condition"], ["genotype", "Genotype"], ["cell_type", "Cell type"], ["stage", "Stage"], ["donor", "Donor or cell line"], ["sex", "Sex"], ["treatment", "Treatment"]].filter(([k]) => s[k]);
  return [el("p.note", {}, el("a", { href: "#datasets" }, "All datasets")), el("h1", {}, d.title), el("p.lead", {}, d.summary),
    el("dl.source", {}, [["Data", [d.record && d.access !== "private" ? el("a", { href: d.record }, `${d.repository.name}, ${d.source}`) : `${d.repository ? d.repository.name + ", " : ""}${d.source}${d.access === "private" ? " (record not open yet)" : ""}`, d.retrieved && `. ${d.retrieved}${d.retrieved_on ? ` ${d.retrieved_on}.` : ""}`]], ["Paper", paperOf(d) ? [d.citation, " ", el("a", { href: d.url }, "Open the paper")] : "None linked to the record."], ["Counts", d.counts_from + "."]].filter(x => x[1]).map(([t, x]) => el("div", {}, el("dt", {}, t), el("dd", {}, x)))),
    d.limits && [el("h2", {}, "Notes"), limits(d.limits)],
    own.length ? [el("h2", {}, "Comparisons"), el("div.cards", {}, own.map(({ c }) => el("a", { href: "#result-" + slug(c.id) }, el("b", {}, c.title), el("span", {}, versus(c, false), c.both && el("small.soft", { style: { display: "block" } }, `${Evidence.flags(c)}. Without them: ${Evidence.size(c, true).join(" vs ")}${c.replicated && !c.replicated_unflagged ? ", not tested" : ""}`), el("small.soft", { style: { display: "block" } }, c.replicated ? "" : "Not tested: fold change only"), c.warning && el("small.soft", { style: { display: "block" } }, "QC note: " + c.warning)))))] : null,
    unused(d, own),
    d.kind === "single_cell" && el("p", {}, el("a", { href: "#cells" + (d.profile_columns ? Evidence.pack([["map", d.id]]) : "") }, "Open the UMAP")),
    qualityPart(d), reuse(d),
    el("details", {}, el("summary", {}, `All ${s.id.length} ${d.kind === "bulk" ? "samples" : "libraries"}`), el("div.scroll", {}, el("table", {}, el("thead", {}, el("tr", {}, cols.map(([, t]) => el("th.t", {}, t)), have.map(m => el("th", {}, metricTitle(m, d.kind))), judged(d) && el("th.t", {}, "Excluded or flagged"))),
      el("tbody", {}, s.id.map((_, i) => el(s.excluded?.[i] === "true" ? "tr.out" : "tr", {}, cols.map(([k]) => el("td.t", {}, k === "id" ? s.id[i] : nice(s[k][i]))), have.map(([k]) => el("td", {}, s[k][i] === "" ? "" : (s[k][i] / metricOf(k, d.kind)[2]).toFixed(1))), judged(d) && el("td.t", {}, isOut(d, i) ? "Excluded: " + s.reason[i] : flagOf(d, i) ? "Flagged: " + flagOf(d, i) : "")))))))];
};

/* ---------- reuse and downloads ---------- */
const megabytes = b => b < 1e5 ? "under 0.1 MB" : (b / 1e6).toFixed(1) + " MB";
/* A plain link on any web host. On the preview host, where pages cannot start a download, the viewer is asked instead. */
const fetchFile = (path, text) => { if (A.files_at) return el("a.button", { href: A.files_at, target: "_blank", rel: "noopener" }, text); const said = el("span.note", { role: "status" });
  return el("span.get", {}, el("a.button", { href: path, download: path.split("/").pop(), onclick: async e => { if (!window.previewHost?.use) return; e.preventDefault(); said.textContent = " Preparing";
    try { const save = await window.previewHost.use("downloads"); if (!save) throw 0; const r = await fetch(path); if (!r.ok) throw 0; await save.save({ filename: path.split("/").pop(), data: await r.blob() }); said.textContent = ""; } catch { said.textContent = " The download did not start."; } } }, text), said); };
/* The same for a table that is already on the page. */
const saveTable = (filename, text, make) => { const said = el("span.note", { role: "status" });
  return el("span.get", {}, el("button", { type: "button", onclick: async () => { said.textContent = "";
    try { await saveFile(filename, new Blob([make() + "\n"], { type: "text/tab-separated-values" })); } catch { said.textContent = " The download did not start."; } } }, text), said); };
const cite = d => d.citation ? `${d.citation} ${d.url || ""}`.trim() : `${d.repository?.name || "Source"}, ${d.source}. ${d.record || ""}`.trim();
const early = d => d.access === "private" && el("span.flag", {}, "Not public yet: do not pass this file on.");
const reuse = d => [el("h2#methods", {}, "Citation and download"),
  el("p", {}, el("b", {}, "Cite: "), cite(d), !d.citation && " No paper is linked to it yet."), el("div.bar", {}, copy("Copy the citation", () => cite(d)), d.download && fetchFile(d.download.file, `Download (${megabytes(d.download.bytes)})`), early(d)), d.held && el("p.flag", {}, "No download here: ", d.held),
  d.methods && el("details", {}, el("summary", {}, "Methods"), el("ul.limits", {}, d.methods.map(m => el("li", {}, m)))),
  el("details", {}, el("summary", {}, "Terms of use"), el("ul.limits", {}, [d.repository && [el("b", {}, "Source: "), d.repository.terms + " ", el("a", { href: d.repository.url }, "Read them"), "."], d.paper_licence && [el("b", {}, "Paper: "), d.paper_licence + ", not the data."], [el("b", {}, "Tables made here: "), A.licence || "licence not chosen yet", "."]].filter(Boolean).map(l => el("li", {}, l))))];
const downloadPage = async () => [el("h1", {}, "Download"), el("p.lead", {}, "One file per dataset: raw counts, samples, results of every comparison, and a README with methods and citation."),
  el("p", {}, A.cite_atlas ? `Please cite the original study and this atlas: ${A.cite_atlas}` : "Please cite the original study."),
  el("div.bar", {}, fetchFile(A.sample_table, "All samples in one table")),
  el("div.files", {}, A.datasets.map(d => el("div", {}, el("b", {}, el("a", { href: "#dataset-" + slug(d.id) }, d.title)), el("small.soft", {}, `${d.source}. ${noun(d, (d.quality || d.samples).id.length)}. Paper: ${d.citation ? (d.paper_licence === "not open access" ? "not open access" : d.paper_licence) : "none linked"}`), d.download ? el("div.bar", {}, fetchFile(d.download.file, `Download (${megabytes(d.download.bytes)})`), early(d)) : el("p.flag", {}, "No download here: ", d.held)))),
  A.connector && [el("h2", {}, "Connector for AI assistants"), el("p", {}, "Lets an assistant that supports the Model Context Protocol answer questions from these tables and draw the figures. It runs on your computer. Open the file with an assistant that installs .mcpb files, or unzip it and start server/index.js with Node.js 18 or later."), el("div.bar", {}, fetchFile(A.connector.file, `Download (${Math.round(A.connector.megabytes)} MB)`))],
  el("h2", {}, "Terms"), el("ul.limits", {}, [...new Map(A.datasets.filter(d => d.repository).map(d => [d.repository.name, d.repository])).values()].map(r => el("li", {}, el("b", {}, r.name + ": "), r.terms + " ", el("a", { href: r.url }, "Read them"), ".")), el("li", {}, el("b", {}, "Tables made here: "), A.licence || "licence not chosen yet", "."), A.code_licence && el("li", {}, el("b", {}, "Code of this site and of the connector: "), A.code_licence + " licence."))];

/* ---------- one comparison ---------- */
const load = async (n, strict = S.strict, kin = false) => get(`${base()}result/${n}${kin ? "-family" : ""}${strict && A.contrasts[n].both ? "-unflagged" : ""}.json.gz`);
/* Both versions of a comparison with flagged samples, at the same thresholds. Numbers only. Where there is a test by family, its two versions follow. */
const versions = async (n, passes, kin) => { const c = A.contrasts[n], both = await Promise.all([load(n, false), load(n, true), ...(c.family ? [load(n, false, true), load(n, true, true)] : [])]), at = new Map(both[1].g.map((g, j) => [g, j])), pairs = both[0].g.map((g, j) => [both[0].l[j], both[1].l[at.get(g)]]).filter(p => p[1] !== undefined);
  const mean = k => pairs.reduce((s, p) => s + p[k], 0) / pairs.length, a = mean(0), b = mean(1), sum = f => pairs.reduce((s, p) => s + f(p), 0), cor = sum(p => (p[0] - a) * (p[1] - b)) / Math.sqrt(sum(p => (p[0] - a) ** 2) * sum(p => (p[1] - b) ** 2));
  return el("div.versions", {}, el("table", {}, el("thead", {}, el("tr", {}, ["Samples", "Mutant vs control", "Upregulated", "Downregulated"].map(x => el("th.t", {}, x)))), el("tbody", {}, both.map((r, i) => { const k = i % 2, own = i > 1, on = own || tested(c, !!k), hits = r.g.map((_, j) => j).filter(j => passes(r, on)(j)), up = hits.filter(j => r.l[j] > 0).length;
    return el(S.strict === !!k && kin === own ? "tr.now" : "tr", {}, [own ? `By family${k ? ", without flagged" : ""}` : k ? "Without flagged" : `All, ${Evidence.flags(c)}`, own ? `${c.family.pairs[k]} pairs` : Evidence.size(c, !!k).join(" vs "), ...(on ? [up, hits.length - up].map(v => v.toLocaleString("en")) : ["not tested", "not tested"])].map(x => el("td.t", {}, x))); }))),
    el("p.note", {}, `Correlation of log2 fold changes between ${c.family ? "the first two rows" : "the two"}: ${cor.toFixed(2)} (Pearson, ${pairs.length.toLocaleString("en")} genes).`)); };
const resultPage = async n => {
  const c = A.contrasts[n], d = data(c.dataset), box = el("div"), groups = el("span"), tagged = i => genes[i] + Evidence.marked(c, genes[i]);
  let edge = { x: 0, y: 0 }, sort = asked("sort") || (tested(c) ? "p" : "size"), limit = 25, text = "", low = askedNumber("count") ?? 50, kin = !!c.family && asked("test") === "family";
  view = () => [["test", kin ? "family" : null], ["fdr", tested(c) ? S.fdr : null], tested(c) ? ["lfc", S.lfc] : ["raw", S.raw], ["count", tested(c) ? null : low], ["samples", c.both ? VERSIONS[S.strict ? 1 : 0][0] : null], ["sort", sort], ["mark", S.gene], ["auto", LOOK.auto], ...LOOK.genes.map(g => ["label", g])];
  const draw = async () => {
    const r = await load(n, S.strict, kin), N = r.g.length, targets = r.g.filter(g => Evidence.own(c, genes[g])).map(g => genes[g]), rep = tested(c), q = whole(d), out = q.id.map((_, i) => i).filter(i => q.excluded?.[i] === "true" && groupOf(c) === q.contrast_group?.[i] && (q.condition[i] === "control" || c.id.split("__").includes(q.genotype?.[i])));
    const cut = rep ? S.lfc : S.raw, passes = (r, rep) => j => Math.abs(r.l[j]) / 1000 >= (rep ? S.lfc : S.raw) && (rep ? r.q[j] !== null && r.q[j] < S.fdr : r.m[j] >= low), pass = passes(r, rep), sides = c.both ? await versions(n, passes, kin) : null, title = c.title + (kin ? ", tested by family" : ""), used = kin ? c.family.samples : c.samples;
    const hit = Uint8Array.from(r.g, (_, j) => pass(j) ? 1 : 0); let up = 0, down = 0; hit.forEach((h, j) => { if (h) r.l[j] > 0 ? up++ : down++; });
    const yv = j => rep ? (r.p[j] === null ? null : Math.min(300, -Math.log10(Math.max(r.p[j], 1e-300)))) : Math.log2((r.m[j] || 0) + 1);
    const pts = []; for (let j = 0; j < N; j++) { const y = yv(j); if (y !== null) pts.push([r.l[j] / 1000, y, j]); }
    const sorted = pts.map(p => Math.abs(p[0])).sort((a, b) => a - b), xmax = edge.x || Math.max(1, sorted[Math.floor(sorted.length * 0.9995)] * 1.05), ymax = edge.y || Math.max(rep ? 3 : 10, pts.reduce((m, p) => Math.max(m, p[1]), 0) * 1.04);
    const clip = pts.map(p => [Math.max(-xmax, Math.min(xmax, p[0])), Math.min(ymax, p[1]), p[2]]), beyond = clip.some((p, i) => p[0] !== pts[i][0] || p[1] !== pts[i][1]);
    const mark = !S.gene ? null : clip.find(p => genes[r.g[p[2]]] === S.gene), marked = mark && mark[2];
    const tag = clip.filter(p => hit[p[2]]).sort((a, b) => rep ? b[1] - a[1] : Math.abs(b[0]) - Math.abs(a[0])), where = new Map(clip.map(p => [r.g[p[2]], p])), cutoff = rep ? r.p.reduce((m, p, j) => r.q[j] !== null && r.q[j] < S.fdr && p > m ? p : m, 0) : 0;
    const again = () => plot.repaint(), chosen = tool.genes("plot-genes", again, i => where.has(i));
    const plot = scatter({ height: W => Math.max(320, Math.min(480, W * 0.72)), domain: [-xmax, xmax, 0, ymax], points: () => clip,
      labels: { x: "log2 fold change", y: rep ? "−log10 p" : "mean count, log2", aria: `${c.title}: fold change against ${rep ? "p-value" : "expression"} for ${N} genes. The table below has the values.` },
      onread: p => { const j = p[2]; return [el("b", {}, genes[r.g[j]]), `log2 fold change ${fc(r.l[j] / 1000)}`, rep ? el("div", {}, `p ${pv(r.p[j])}, FDR ${pv(r.q[j])}`) : el("div", {}, `mean count ${Math.round(r.m[j]).toLocaleString("en")}`), geneLink(r.g[j]), " ", labelLink(chosen, r.g[j])]; },
      draw: (g, X, Y, W, H) => { const w = 2.2 * Math.sqrt(LOOK.dot); if (LOOK.lines) { g.lineWidth = 1; g.strokeStyle = css("var(--axis)"); const line = (a, b, c, d) => { g.beginPath(); g.moveTo(a, b); g.lineTo(c, d); g.stroke(); }; if (cutoff) line(X(-xmax), Y(-Math.log10(cutoff)), X(xmax), Y(-Math.log10(cutoff))); if (cut) for (const v of [-cut, cut]) if (cut < xmax) line(X(v), Y(0), X(v), Y(ymax)); }
        g.fillStyle = css("var(--ctl)"); g.globalAlpha = 0.35; dots(g, clip.filter(p => !hit[p[2]]).map(p => [X(p[0]), Y(p[1])]), w / 2);
        g.globalAlpha = 0.8; for (const [tone, side] of [[LOOK.up, 1], [LOOK.down, -1]]) { g.fillStyle = tone; for (const p of clip) if (hit[p[2]] && p[0] * side > 0) dot(g, X(p[0]), Y(p[1]), 2.6 * Math.sqrt(LOOK.dot)); } g.globalAlpha = 1;
        const wanted = [...new Set([S.gene, ...LOOK.genes])].map(n => n && find(n)).filter(i => i !== null && where.has(i)); for (const i of wanted) { const p = where.get(i); ring(g, X(p[0]), Y(p[1]), hit[p[2]] ? p[0] > 0 ? LOOK.up : LOOK.down : css("var(--ctl)")); }
        label(g, W, H, wanted.map(i => [tagged(i), X(where.get(i)[0]), Y(where.get(i)[1])]), tag.filter(p => !wanted.includes(r.g[p[2]])).slice(0, LOOK.auto).map(p => [tagged(r.g[p[2]]), X(p[0]), Y(p[1])])); } });
    const tsv = list => ["gene\tlog2FoldChange\tlfcSE\tpvalue\tFDR\tmeanCount", ...list.map(j => [genes[r.g[j]], r.l[j] / 1000, r.s[j] === null ? "" : r.s[j] / 1000, r.p[j] ?? "", r.q[j] ?? "", r.m[j]].join("\t"))].join("\n");
    const table = el("div"), rows = () => {
      const q = text.toUpperCase(), list = []; for (let j = 0; j < N; j++) if (q ? upper[r.g[j]].includes(q) : hit[j]) list.push(j);
      list.sort(sort === "p" && rep ? (a, b) => (r.p[a] ?? 2) - (r.p[b] ?? 2) : sort === "up" ? (a, b) => r.l[b] - r.l[a] : sort === "down" ? (a, b) => r.l[a] - r.l[b] : (a, b) => Math.abs(r.l[b]) - Math.abs(r.l[a]));
      fill(table, list.length ? el("div.scroll", {}, el("table", {}, el("thead", {}, el("tr", {}, ["Gene", "log2 FC", ...(rep ? ["FDR", "p", "95% CI"] : []), "Mean count"].map(t => el("th", {}, t)))),
        el("tbody", {}, list.slice(0, limit).map(j => el("tr", {}, el("td", {}, el("a", { href: "#gene-" + slug(genes[r.g[j]]) }, genes[r.g[j]]), Evidence.marked(c, genes[r.g[j]])), el("td", {}, fc(r.l[j] / 1000)), rep && [el("td", {}, pv(r.q[j])), el("td", {}, pv(r.p[j])), el("td", {}, `${fc((r.l[j] - 1.96 * r.s[j]) / 1000)} to ${fc((r.l[j] + 1.96 * r.s[j]) / 1000)}`)], el("td", {}, Math.round(r.m[j]).toLocaleString("en"))))))) : el("p.soft", {}, q ? "This gene was not measured in this comparison." : "No gene passes these thresholds."),
        el("div.bar", {}, list.length > limit && el("button", { type: "button", onclick: () => { limit += 50; rows(); } }, `Show more of ${list.length.toLocaleString("en")}`), list.length > 0 && !d.held && copy("Copy this list", () => tsv(list)))); };
    rows();
    const ses = rep ? r.s.filter((v, j) => v !== null && r.m[j] >= A.min_mean) : [], able = rep ? 2.8 * median(ses) / 1000 : 0;
    const re = f => v => { f(v); limit = 25; draw(); };
    groups.textContent = kin ? `${c.family.pairs[S.strict ? 1 : 0]} patient-parent pairs` : versus(c);
    fill(box, 
      el("p.lead", {}, rep ? `${up.toLocaleString("en")} genes upregulated and ${down.toLocaleString("en")} downregulated at FDR < ${S.fdr}${S.lfc ? ` and a log2 change of at least ${S.lfc}` : ""}, of ${N.toLocaleString("en")} measured.` : `Not tested: no replicates. ${up.toLocaleString("en")} genes higher and ${down.toLocaleString("en")} lower at these thresholds.`), out.length ? el("p.note", {}, `Excluded, below the minimum size: ${out.map(i => who(d, i)).join("; ")}.`) : null,
      c.both && [el("div.bar", {}, quality(() => draw()), c.family && el("div.chips", { role: "group", "aria-label": "Test" }, [["Mutant vs control", false], ["By family", true]].map(([t, v]) => chip(t, kin === v, () => { kin = v; draw(); })))), sides],
      c.family && el("p.note", {}, Evidence.byFamily(c, S.strict)),
      !(S.strict && c.both) && used && el("details", {}, el("summary", {}, `Samples (${used.split(";").length})${rep ? " and power" : ""}`), el("p.note", {}, used.split(";").map(x => { const i = q.id.indexOf(x); return i < 0 ? x : named({ samples: q }, i); }).join("; ")),
        rep && el("p.note", {}, `Minimum detectable change: ${(2 ** able).toFixed(1)}-fold, for a gene of median standard error at 80% power and nominal p < 0.05.`)),
      el("div.bar", {}, rep ? number("fdr", "FDR threshold", S.fdr, 0.01, re(v => { S.fdr = v; store.set("fdr", v); })) : number("low", "Minimum mean count", low, 10, re(v => { low = v; })), number("lfc", "Minimum |log2 fold change|", cut, 0.1, re(v => { const k = rep ? "lfc" : "raw"; S[k] = v; store.set(k, v); }))),
      S.gene && el("p.marked", {}, el("b", {}, S.gene + ": "), mark ? `log2 fold change ${fc(r.l[marked] / 1000)}${rep ? `, FDR ${pv(r.q[marked])}` : ""}, circled in the plot. ` : "below the expression filter in this comparison.  ", el("a", { href: "#gene-" + slug(S.gene), "data-back": true }, `Back to ${S.gene}`), " ", el("button", { type: "button", onclick: () => { S.gene = null; draw(); } }, "Stop marking it")),
      figure(rep ? title : `${c.title} (no replication, not tested)`, from(d), { tools: [chosen, tool.number("plot-auto", "Automatic labels", "auto", 1, again, 60), tool.number("plot-dot", "Dot size", "dot", 0.25, again, 4), [["x", "Fold change axis to"], ["y", rep ? "−log10 p axis to" : "Count axis to"]].map(([k, t]) => el("label", { for: "plot-" + k }, t, el("input", { id: "plot-" + k, type: "number", min: 0, step: 1, value: edge[k] || "", placeholder: "auto", onchange: e => { edge[k] = Math.max(0, parseFloat(e.target.value) || 0); draw(); } }))),
        tool.tone("plot-up", rep ? "Upregulated" : "Higher", "up", again), tool.tone("plot-down", rep ? "Downregulated" : "Lower", "down", again), tool.tick("plot-lines", "Threshold lines", "lines", again)] }, el("div.legend.note", {}, el("span", {}, el("i.key", { style: { "--k": LOOK.up } }), "higher in mutant"), el("span", {}, el("i.key", { style: { "--k": LOOK.down } }), "lower in mutant"), el("span", {}, el("i.key", { style: { "--k": "var(--ctl)" } }), "below the thresholds")), plot), (targets.length || beyond) && el("p.note", {}, [targets.length && "†: the mutated gene itself.", beyond && "Dots on the border: beyond the axis."].filter(Boolean).join(" ")), el("div.bar", {}, !d.held && saveTable(`${c.id}${kin ? ".family" : ""}${S.strict && c.both ? ".unflagged" : ""}.tsv`, "Download this comparison", () => tsv(r.g.map((_, j) => j))), copy("Copy the citation", () => cite(d)), el("a", { href: "#dataset-" + slug(d.id), style: { padding: "10px 0" }, onclick: () => { target = "methods"; } }, "Methods and terms")),
      el("h2", {}, "Genes"), el("div.bar", {}, el("label.wide", { for: "filter" }, "Find a gene", el("input", { id: "filter", type: "search", value: text, oninput: e => { text = e.target.value.trim(); limit = 25; rows(); } })),
        choice("sort", "Sort by", [...(rep ? [["p", "p-value"]] : []), ["size", "Absolute fold change"], ["up", "Highest fold change"], ["down", "Lowest fold change"]], sort, v => { sort = v; rows(); })), table);
  };
  await draw();
  return [el("p.note", {}, el("a", { href: "#dataset-" + slug(d.id) }, d.title)), el("h1", {}, c.title),
    el("p", {}, groups, ". ", c.warning && `QC note: ${c.warning}. `, Evidence.related(c) && `${Evidence.related(c)} `, el("a", { href: "#compare-" + withKin(n).map(k => slug(A.contrasts[k].id)).join("---") }, "Compare gene lists"), A.enriched?.includes(n) && [" · ", el("a", { href: "#enrichment-" + slug(c.id) }, "Gene set enrichment")]), c.note && el("p.flag", {}, c.note), origin(d), box,
    d.limits && el("details", { open: true }, el("summary", {}, "Notes"), limits(d.limits))];
};

/* ---------- intersections of gene lists ---------- */
const AT_ONCE = 6, SIDES = [["up", 1, "Upregulated in mutant", "Higher in mutant"], ["down", -1, "Downregulated in mutant", "Lower in mutant"]];
const SET = store.get("lists", { how: "fdr", top: 200, low: null, exact: true, single: false, auto: false, chosen: false }), setting = (k, v) => { SET[k] = v; if (k === "how") { SET.auto = false; SET.chosen = true; } store.set("lists", SET); };
const picks = [];
const place = c => c.tissue || c.system;
const near = n => A.contrasts.map((c, k) => k).filter(k => k !== n && place(A.contrasts[k]) === place(A.contrasts[n]));
/* A comparison with company from its own tissue: other systems and tested ones first. */
const withKin = n => { const C = A.contrasts, worth = k => (C[k].replicated ? 2 : 0) + (C[k].system !== C[n].system ? 1 : 0); return [n, ...near(n).sort((a, b) => worth(b) - worth(a)).slice(0, 2)]; };
const byTissue = (id, label, value, set, only, first) => { const by = new Map(); A.contrasts.forEach((c, n) => { if (!only(n)) return; const t = place(c); if (!by.has(t)) by.set(t, []); by.get(t).push(n); });
  return el("label.wide", { for: id }, label, el("select", { id, onchange: e => { if (e.target.value !== "") set(+e.target.value); } }, first && el("option", { value: "" }, first), [...by].map(([t, ns]) => el("optgroup", { label: t }, ns.map(n => el("option", { value: n, selected: n === value }, A.contrasts[n].title + (A.contrasts[n].replicated ? "" : " (not replicated)"))))))); };
/* One gene list per comparison and direction. Only genes measured well enough in every chosen comparison take part: they are the background. */
const listsOf = async ns => {
  const C = A.contrasts, R = await Promise.all(ns.map(n => load(n, false))), byFdr = ns.map(n => SET.how === "fdr" && C[n].replicated), low = SET.low ?? (byFdr.every(Boolean) ? A.min_mean : 50), at = R.map(r => new Map(r.g.map((g, j) => [g, j])));
  const back = R[0].g.filter(g => R.every((r, k) => { const j = at[k].get(g); return j !== undefined && r.m[j] >= low; })), lfc = (k, g) => R[k].l[at[k].get(g)] / 1000;
  const list = side => ns.map((n, k) => { if (byFdr[k]) return new Set(back.filter(g => { const j = at[k].get(g), q = R[k].q[j], l = R[k].l[j] / 1000; return q !== null && q < S.fdr && l * side > 0 && Math.abs(l) >= S.lfc; }));
    return new Set(back.filter(g => lfc(k, g) * side > 0 && Math.abs(lfc(k, g)) >= S.lfc).sort((a, b) => side * (lfc(k, b) - lfc(k, a))).slice(0, SET.top)); });
  return { ns, back, low, byFdr, lfc, up: list(1), down: list(-1) };
};
/* Every combination of the chosen lists that holds a gene, and how many genes random lists of the same sizes would share. */
const combine = (sets, total, exact) => { const n = sets.length, own = new Map(), masks = new Map();
  sets.forEach((s, k) => s.forEach(g => masks.set(g, (masks.get(g) || 0) | (1 << k))));
  masks.forEach((m, g) => { if (exact) own.has(m) ? own.get(m).push(g) : own.set(m, [g]); else for (let sub = m; sub; sub = (sub - 1) & m) own.has(sub) ? own.get(sub).push(g) : own.set(sub, [g]); });
  return [...own].map(([mask, list]) => ({ mask, genes: list, degree: sets.filter((_, k) => mask >> k & 1).length, chance: total * sets.reduce((p, s, k) => p * (mask >> k & 1 ? s.size / total : exact ? 1 - s.size / total : 1), 1) }))
    .sort((a, b) => b.genes.length - a.genes.length || a.degree - b.degree || a.mask - b.mask); };
const some = v => v >= 10 ? Math.round(v).toLocaleString("en") : v >= 0.1 ? v.toFixed(1) : v > 0 ? "<0.1" : "0";
/* An UpSet plot on a canvas: bars above, and below each bar the lists it belongs to. On a narrow screen the names stand above their row of dots. */
const upset = ({ names, sizes, bars, tone, aria, chosen, pick }) => {
  const canvas = el("canvas.upset", { role: "img", "aria-label": aria }), g = canvas.getContext("2d"), ROW = W => W < 620 ? 46 : 30, TOP = 26, BARS = 190; let W = 0, spots = [];
  const tall = w => TOP + BARS + 14 + names.length * ROW(w) + 4;
  const drawOn = (g, W, H) => {
    const slim = W < 620, row = ROW(W), ink = css("var(--ink)"), soft = css("var(--soft)"), line = css("var(--line)"), faint = css("var(--edge)"), base = TOP + BARS, L = slim ? 40 : 400, step = Math.min(slim ? 40 : 60, (W - L - 8) / bars.length), wide = Math.min(32, step * 0.6), X = i => L + step * (i + 0.5);
    const most = Math.max(...bars.map(b => Math.max(b.genes.length, b.chance)), 1), unit = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 2000, 5000].find(u => most / u <= 5) || 1e4, Y = v => base - BARS * v / (most * 1.04);
    g.clearRect(0, 0, W, H); g.font = "13px system-ui,sans-serif"; g.lineWidth = 1; g.textAlign = "right"; const now = chosen();
    if (now >= 0 && !paper) { g.fillStyle = css("var(--panel)"); g.fillRect(X(now) - step / 2, 0, step, H); }
    for (let v = 0; v <= most * 1.04; v += unit) { g.strokeStyle = v ? line : css("var(--axis)"); g.beginPath(); g.moveTo(L, Y(v)); g.lineTo(W - 4, Y(v)); g.stroke(); g.fillStyle = soft; g.fillText(v.toLocaleString("en"), L - 6, Y(v) + 4); }
    if (!slim) { g.save(); g.translate(L - 48, TOP + BARS / 2); g.rotate(-Math.PI / 2); g.textAlign = "center"; g.fillText("genes", 0, 0); g.restore(); g.textAlign = "left"; g.fillText("genes in list", 4, base + 6); }
    const big = Math.max(...sizes, 1), late = [];
    names.forEach((name, k) => { const y = base + 14 + row * k, mid = slim ? y + 32 : y + row / 2; if (k % 2 === 0) { g.globalAlpha = 0.5; g.fillStyle = css("var(--panel)"); g.fillRect(0, y, W, row); g.globalAlpha = 1; } g.fillStyle = ink; g.textAlign = slim ? "left" : "right"; const size = `${sizes[k].toLocaleString("en")}`, room = slim ? W - 8 : 306; g.font = `${slim ? "600 " : ""}13px system-ui,sans-serif`;
      const end = slim ? `: ${size} genes` : ""; let t = name; while (g.measureText(t + end).width > room && t.length > 8) t = t.slice(0, -2).trimEnd() + "…"; t += end; if (!slim) g.fillText(t, L - 14, mid + 4); else late.push([t, y + 15]);
      if (!slim) { g.fillStyle = soft; g.textAlign = "left"; g.fillText(size, 4, mid + 4); g.fillStyle = faint; g.fillRect(42, mid - 4, Math.max(1, 34 * sizes[k] / big), 8); }
      bars.forEach((b, i) => { g.fillStyle = b.mask >> k & 1 ? ink : line; dot(g, X(i), mid, slim ? 5 : 6); }); });
    const middle = k => base + 14 + row * k + (slim ? 32 : row / 2);
    bars.forEach((b, i) => { const on = names.map((_, k) => k).filter(k => b.mask >> k & 1); if (on.length > 1) { g.strokeStyle = ink; g.lineWidth = 2; g.beginPath(); g.moveTo(X(i), middle(on[0])); g.lineTo(X(i), middle(on[on.length - 1])); g.stroke(); }
      g.fillStyle = tone(); g.fillRect(X(i) - wide / 2, Y(b.genes.length), wide, base - Y(b.genes.length)); g.strokeStyle = ink; g.lineWidth = 2; g.beginPath(); g.moveTo(X(i) - wide / 2 - 4, Y(b.chance)); g.lineTo(X(i) + wide / 2 + 4, Y(b.chance)); g.stroke();
      g.fillStyle = ink; g.textAlign = "center"; g.font = "600 13px system-ui,sans-serif"; g.fillText(b.genes.length.toLocaleString("en"), X(i), Math.min(Y(b.genes.length), Y(b.chance)) - 6); });
    g.font = "600 13px system-ui,sans-serif"; g.textAlign = "left"; g.lineJoin = "round"; for (const [t, y] of late) { g.fillStyle = css("var(--bg)"); g.fillRect(0, y - 14, W, 19); g.fillStyle = ink; g.fillText(t, 4, y); }
    if (!paper) spots = bars.map((_, i) => [X(i), step]);
  };
  const paint = () => { W = canvas.clientWidth; if (!W) return; const H = tall(W), r = Math.min(devicePixelRatio || 1, 3); canvas.style.height = H + "px"; canvas.width = W * r; canvas.height = H * r; g.setTransform(r, 0, 0, r, 0, 0); drawOn(g, W, H); };
  canvas.addEventListener("click", e => { const x = e.clientX - canvas.getBoundingClientRect().x, i = spots.findIndex(([m, s]) => Math.abs(x - m) <= s / 2); if (i >= 0) pick(i); });
  new ResizeObserver(() => { if (canvas.clientWidth !== W) paint(); }).observe(canvas); new MutationObserver(paint).observe(document.documentElement, { attributes: true, attributeFilter: ["data-look"] });
  return Object.assign(canvas, { drawOn, tall, repaint: () => { if (W) paint(); } });
};
const intersections = async rest => {
  const C = A.contrasts, known = ids => ids.map(x => C.findIndex(c => c.id === x || slug(c.id) === x)).filter(n => n >= 0);
  const lacking = rest ? rest.split(/~|---/).filter(x => !known([x]).length) : []; if (rest) picks.splice(0, 9, ...new Set(known(rest.split(/~|---/)))); picks.splice(AT_ONCE);
  if (!picks.length) picks.push(...known(A.compare_first || [])); if (!picks.length) picks.push(...withKin(Math.max(0, C.findIndex(c => c.replicated))));
  const box = el("div"), pairs = el("div"), open = { up: askedNumber("up") || 0, down: askedNumber("down") || 0 };
  view = () => [["lists", SET.how], ["fdr", S.fdr], ["top", SET.top], ["lfc", S.lfc], ["count", SET.low], ["exact", SET.exact], ["single", SET.single], ["up", open.up], ["down", open.down], ...pair.filter(n => n !== null && n >= 0).map(n => ["pair", C[n].id])];
  if (given.has("pair")) { const two = known(given.get("pair")); if (two.length === 2) [pair[0], pair[1]] = two; }
  if (SET.auto) { SET.how = "fdr"; SET.auto = false; } let fresh = SET.how === "fdr" && !SET.chosen; /* first visit: lists that share nothing by FDR open as top genes */
  const draw = async () => {
    history.replaceState(null, "", here("compare-" + picks.map(n => slug(C[n].id)).join("---"))); was = location.hash;
    let D = await listsOf(picks); if (fresh && SET.how === "fdr" && !SIDES.some(([key]) => combine(D[key], D.back.length, true).some(b => b.degree > 1))) { SET.how = "top"; SET.auto = true; D = await listsOf(picks); } fresh = false;
    const names = D.ns.map((n, k) => C[n].title + (D.byFdr[k] || SET.how === "top" ? "" : " *")), again = () => { open.up = open.down = 0; draw(); };
    const rule = k => D.byFdr[k] ? `FDR < ${S.fdr}` : `Top ${SET.top} by fold change`, linked = [...new Set(D.ns.map(n => C[n].system))].map(s => D.ns.filter(n => C[n].system === s)).filter(l => l.length > 1), poor = D.ns.filter(n => C[n].warning), held = D.ns.some(n => data(C[n].dataset).held);
    const both = D.back.filter(g => D.up.some(s => s.has(g)) && D.down.some(s => s.has(g))).length, mixedRules = new Set(D.byFdr).size > 1;
    const panel = ([key, side, tested, ranked]) => { const heading = D.byFdr.every(Boolean) ? tested : ranked;
      const all = combine(D[key], D.back.length, SET.exact).filter(b => SET.single || b.degree > 1), bars = all.slice(0, innerWidth < 700 ? 8 : 16), title = `${heading}: ${SET.exact ? "genes in exactly these lists" : "genes in at least these lists"}`, spot = el("div");
      if (!bars.length) return [el("h2", {}, heading), el("p", {}, D.ns.length < 2 ? "Add a second comparison to see shared genes." : `No gene is in two or more of these lists, which hold ${D[key].map(s => s.size.toLocaleString("en")).join(", ")} genes.`), D.ns.length > 1 && D.byFdr.some(Boolean) && el("button", { type: "button", onclick: () => { setting("how", "top"); again(); } }, "Use the top genes by fold change instead")];
      open[key] = Math.min(open[key], bars.length - 1); const plot = upset({ names, sizes: D[key].map(s => s.size), bars, tone: () => LOOK[key], chosen: () => open[key], pick: i => { open[key] = i; plot.repaint(); show(); }, aria: `UpSet plot. ${bars.map(b => `${D.ns.filter((_, k) => b.mask >> k & 1).map(n => C[n].title).join(" and ")}: ${b.genes.length} genes, ${some(b.chance)} expected by chance`).join(". ")}` });
      let limit = 15; const words = b => D.ns.filter((_, k) => b.mask >> k & 1).map(n => C[n].title).join(" + ");
      const show = () => { const b = bars[open[key]], size = g => D.ns.reduce((s, _, k) => s + (b.mask >> k & 1 ? Math.abs(D.lfc(k, g)) : 0), 0), list = [...b.genes].sort((x, y) => size(y) - size(x)), few = list.slice(0, 20);
        fill(spot, el("div.bar", {}, choice(`bar-${key}`, "Genes behind the bar", bars.map((o, i) => [i, `${o.genes.length}: ${words(o)}`]), open[key], v => { open[key] = +v; limit = 15; plot.repaint(); show(); }, ".wide")),
          el("p", { role: "status" }, el("b", {}, count(list.length, "gene")), `, ${some(b.chance)} expected by chance.`), !held && el("div.bar", {}, copy("Copy the gene symbols", () => list.map(g => genes[g]).join("\n"))),
          el("div.scroll", {}, el("table", {}, el("thead", {}, el("tr", {}, el("th", {}, "Gene"), D.ns.map(n => el("th", {}, C[n].title)))), el("tbody", {}, list.slice(0, limit).map(g => el("tr", {}, el("td", {}, el("a", { href: "#gene-" + slug(genes[g]) }, genes[g])), D.ns.map((_, k) => el("td", {}, D[key][k].has(g) ? el("b", {}, fc(D.lfc(k, g))) : el("span.soft", {}, fc(D.lfc(k, g)))))))))),
          el("p.note", {}, "Log2 fold changes. Bold: in the list of that comparison."),
          el("div.bar", {}, list.length > limit && el("button", { type: "button", onclick: () => { limit += 50; show(); } }, `Show more of ${list.length.toLocaleString("en")}`), !held && copy("Copy with fold changes", () => [["gene", ...D.ns.map(n => C[n].title)].join("\t"), ...list.map(g => [genes[g], ...D.ns.map((_, k) => D.lfc(k, g).toFixed(3))].join("\t"))].join("\n")),
            el("a", { href: "#list-" + few.map(g => slug(genes[g])).join("---"), style: { padding: "10px 0" } }, few.length < list.length ? "First 20 genes in every comparison" : "These genes in every comparison"))); };
      show();
      return [el("h2", {}, heading), figure(title, D.ns.map(n => data(C[n].dataset).source).filter((x, i, a) => a.indexOf(x) === i).join(", "), { tools: [tool.tone("sets-" + key, "Colour", key, () => plot.repaint())] },
        el("div.legend.note", {}, el("span", {}, el("i.key", { style: { "--k": LOOK[key] } }), SET.exact ? "genes in exactly the marked lists" : "genes in at least the marked lists"), el("span", {}, el("i.lineKey.chance"), "expected by chance")), plot,
        el("p.note", {}, `Of ${D.back.length.toLocaleString("en")} genes measured in all.${D.byFdr.every(Boolean) ? "" : ` ${mixedRules ? "* Not tested: " : "Lists: "}the ${SET.top} genes with the largest fold change.`}`)),
        all.length > bars.length && el("p.note", {}, `The ${bars.length} largest of ${all.length} intersections are shown.`), spot]; };
    fill(box, el("p", {}, `Genes that change in the same direction in up to ${AT_ONCE} comparisons, among the genes measured in all of them.`),
      el("ul.plain.picks", {}, D.ns.map((n, k) => el("li", {}, el("i.key", { style: { "--k": colour(C[n]) } }), el("div", {}, el("a", { href: "#result-" + slug(C[n].id) }, C[n].title), el("small.soft", {}, `${versus(C[n], false)}. ${rule(k)}: ${D.up[k].size.toLocaleString("en")} up, ${D.down[k].size.toLocaleString("en")} down`, C[n].replicated ? "" : ". Not replicated", C[n].warning && ` · QC note: ${C[n].warning}`)),
        D.ns.length > 1 && el("button", { type: "button", "aria-label": "Remove " + C[n].title, onclick: () => { picks.splice(picks.indexOf(n), 1); again(); } }, "Remove")))),
      el("div.bar", {}, picks.length < AT_ONCE ? byTissue("add-set", "Add a comparison", null, v => { picks.push(v); again(); }, n => !picks.includes(n), "Choose, listed by tissue") : el("p.note", {}, `${AT_ONCE} comparisons is the most that can be read in one plot.`)),
      el("div.bar", {}, choice("set-how", "Gene lists", [["fdr", "By FDR where replicated, else top genes"], ["top", "Top genes by fold change in all"]], SET.how, v => { setting("how", v); again(); }), D.byFdr.some(Boolean) && number("set-fdr", "FDR threshold", S.fdr, 0.01, v => { S.fdr = v; store.set("fdr", v); again(); }), !D.byFdr.every(Boolean) && number("set-top", "Top genes per direction", SET.top, 50, v => { setting("top", Math.max(1, Math.round(v))); again(); }),
        number("set-lfc", "Minimum |log2 fold change|", S.lfc, 0.1, v => { S.lfc = v; store.set("lfc", v); again(); }), number("set-low", "Minimum mean count", D.low, 10, v => { setting("low", Math.max(A.min_mean, v)); again(); })),
      el("div.bar", {}, choice("set-exact", "Count genes in", [["1", "exactly the marked lists"], ["0", "at least the marked lists"]], SET.exact ? "1" : "0", v => { setting("exact", v === "1"); again(); }), el("label.tick", { for: "set-single" }, el("input", { id: "set-single", type: "checkbox", checked: SET.single, onchange: e => { setting("single", e.target.checked); again(); } }), "Show genes of one list only")),
      linked.length ? el("div.linked", {}, linked.map(l => el("p.flag", {}, `Same system: ${l.map(n => C[n].title).join("; ")}.`))) : null,
      SIDES.map(panel),
      both ? el("p", {}, `${count(both, "gene")} ${both === 1 ? "is" : "are"} in an upregulated list of one comparison and a downregulated list of another.`) : null,
      el("p.note", {}, "Expected by chance: mean overlap of random lists of the same sizes. ", el("a", { href: "#about" }, "Methods")));
    await pairwise(pairs);
  };
  await draw();
  return [el("h1", {}, "Intersections of gene lists"), lacking.length && el("p.flag", {}, `The link names ${count(lacking.length, "comparison")} that this atlas does not have: ${lacking.join(", ")}.`), box, pairs];
};
/* Spearman correlation of two columns; ties share a rank. */
const spearman = pts => { const rank = i => { const o = pts.map((_, k) => k).sort((x, y) => pts[x][i] - pts[y][i]), r = new Float64Array(pts.length); for (let k = 0; k < o.length;) { let e = k; while (e + 1 < o.length && pts[o[e + 1]][i] === pts[o[k]][i]) e++; for (let j = k; j <= e; j++) r[o[j]] = (k + e) / 2; k = e + 1; } return r; };
  const x = rank(0), y = rank(1), mid = (pts.length - 1) / 2; let xy = 0, xx = 0, yy = 0; for (let k = 0; k < x.length; k++) { xy += (x[k] - mid) * (y[k] - mid); xx += (x[k] - mid) ** 2; yy += (y[k] - mid) ** 2; } return xy / Math.sqrt(xx * yy); };
/* Two comparisons gene by gene. Only within a tissue: across tissues a correlation of all fold changes says more about the tissues than about the mutation. */
const pair = [null, null];
const pairwise = async box => {
  const C = A.contrasts, able = n => near(n).length > 0;
  if (pair[0] === null || !able(pair[0])) { pair[0] = picks.find(n => near(n).some(k => picks.includes(k))) ?? picks.find(able) ?? C.findIndex((_, n) => able(n)); pair[1] = null; }
  const draw = async () => {
    const [a] = pair; if (a < 0) return; const kin = near(a);
    if (!kin.includes(pair[1])) pair[1] = kin.find(k => picks.includes(k)) ?? withKin(a)[1];
    const b = pair[1];
    const [ra, rb] = await Promise.all([load(a, false), load(b, false)]), at = new Map(rb.g.map((g, j) => [g, j]));
    const pts = []; ra.g.forEach((g, j) => { const k = at.get(g); if (k !== undefined && ra.m[j] >= A.min_mean && rb.m[k] >= A.min_mean) pts.push([ra.l[j] / 1000, rb.l[k] / 1000, g, j, k]); });
    const lim = i => { const s = pts.map(p => Math.abs(p[i])).sort((x, y) => x - y); return Math.max(0.5, (s[Math.floor(s.length * 0.998)] || 1) * 1.1); }, X1 = lim(0), Y1 = lim(1);
    const clip = pts.map(p => [Math.max(-X1, Math.min(X1, p[0])), Math.max(-Y1, Math.min(Y1, p[1])), ...p.slice(2)]);
    const both = C[a].replicated && C[b].replicated, hit = p => both && ra.q[p[3]] !== null && ra.q[p[3]] < S.fdr && rb.q[p[4]] !== null && rb.q[p[4]] < S.fdr, hits = clip.filter(hit), agree = hits.filter(p => p[0] * p[1] > 0).length;
    const same = pts.filter(p => p[0] * p[1] > 0).length / pts.length, linked = C[a].system === C[b].system;
    const where = new Map(clip.map(p => [p[2], p])), again = () => plot.repaint(), chosen = tool.genes("pair-genes", again, i => where.has(i));
    const plot = scatter({ square: true, domain: [-X1, X1, -Y1, Y1], points: () => clip, labels: { x: "log2 fold change, " + C[a].title, y: "log2 fold change, " + C[b].title, aria: `Fold changes of ${pts.length} genes in the two comparisons` },
      onread: p => [el("b", {}, genes[p[2]]), `${fc(ra.l[p[3]] / 1000)} and ${fc(rb.l[p[4]] / 1000)}`, el("br"), geneLink(p[2]), " ", labelLink(chosen, p[2])],
      draw: (g, X, Y, W, H) => { const k = Math.sqrt(LOOK.dot), w = 2.2 * k; g.fillStyle = css("var(--ctl)"); g.globalAlpha = 0.35; dots(g, clip.map(p => [X(p[0]), Y(p[1])]), w / 2); g.globalAlpha = 0.9; g.fillStyle = css("var(--KMT2D)"); for (const p of hits) dot(g, X(p[0]), Y(p[1]), 3 * k); g.globalAlpha = 1;
        const wanted = LOOK.genes.map(find).filter(i => where.has(i)); for (const i of wanted) ring(g, X(where.get(i)[0]), Y(where.get(i)[1]), hit(where.get(i)) ? css("var(--KMT2D)") : css("var(--ctl)")); label(g, W, H, wanted.map(i => [genes[i], X(where.get(i)[0]), Y(where.get(i)[1])]), []); } });
    const x = scale(-1, 1);
    fill(box,
      el("h2", {}, "Fold changes in two comparisons"), el("div.bar", {}, byTissue("first", "First comparison", a, v => { pair[0] = v; pair[1] = null; draw(); }, n => near(n).length > 0), byTissue("second", "Second comparison", b, v => { pair[1] = v; draw(); }, n => near(a).includes(n))),
      el("div.two", {}, el("div", {}, figure(`${C[a].title} vs ${C[b].title}`, [...new Set([a, b].map(n => data(C[n].dataset).source))].join(" and "), { tools: [chosen, tool.number("pair-dot", "Dot size", "dot", 0.25, again, 4)] }, plot), [...new Set([a, b].map(n => data(C[n].dataset)))].map(origin)), el("div", {}, el("p.lead", {}, `Spearman correlation ${r2(spearman(pts))}, ${pts.length.toLocaleString("en")} genes. ${Math.round(100 * same)}% change in the same direction (chance: 50%).`),
        linked && el("div.linked", {}, el("p.flag", {}, "Same system: they " + kinship() + ".")),
        [a, b].filter(n => C[n].warning).map(n => el("p.note", {}, `${C[n].title}, QC note: ${C[n].warning}.`)),
        clip.some((p, i) => p[0] !== pts[i][0] || p[1] !== pts[i][1]) && el("p.note", {}, "Dots on the border: beyond the axis."),
        both ? el("p", {}, hits.length ? `${count(hits.length, "gene")} ${hits.length === 1 ? "is" : "are"} significant at FDR < ${S.fdr} in both, ${agree} in the same direction.` : `No gene is significant at FDR < ${S.fdr} in both.`) : el("p", {}, "No FDR: at least one comparison is not tested."))));
  };
  await draw();
};

/* ---------- cells ---------- */
/* Centre of the most crowded square of a 16 by 16 grid: where a class label belongs. */
const densest = pts => { const n = new Map(); let best = null; for (const p of pts) { const k = Math.floor(p[0] * 16) * 100 + Math.floor(p[1] * 16), b = n.get(k) || [0, 0, 0]; b[0]++; b[1] += p[0]; b[2] += p[1]; n.set(k, b); if (!best || b[0] > best[0]) best = b; } return [best[1] / best[0], best[2] / best[0]]; };
/* Class names at one place for every view of a map, so that two maps can be compared. */
const classNames = m => m.classes.map((name, k) => { if (name === "unclear" || !m.x) return null; const own = []; m.c.forEach((c, j) => { if (c === k) own.push([m.x[j], 1 - m.y[j]]); }); return own.length < 60 ? null : [cellName(name), ...densest(own), own.length, k]; }).filter(Boolean).sort((a, b) => b[3] - a[3]);
const writeNames = (g, X, Y, names) => { g.globalAlpha = 1; g.font = "600 13px system-ui,sans-serif"; g.textAlign = "center"; g.lineWidth = 4; g.strokeStyle = css("var(--bg)"); g.fillStyle = css("var(--ink)"); g.lineJoin = "round"; const used = [], right = X(1.01);
  for (const [name, mx, my] of names) { const w = g.measureText(name).width / 2, cx = Math.max(w + 4, Math.min(right - w - 4, X(mx))); let cy = Y(my), ok = false; const free = y => y > 12 && !used.some(u => Math.abs(u[0] - cx) < u[2] + w + 4 && Math.abs(u[1] - y) < 16);
    for (const move of [0, 16, -16, 32, -32, 48, -48]) if (free(cy + move)) { cy += move; ok = true; break; } if (!ok) continue; used.push([cx, cy, w]); g.strokeText(name, cx, cy); g.fillText(name, cx, cy); } };
const mixKey = (K, tone) => el("div.legend.note", {}, K.map((name, k) => el("span", {}, el("i.key", { style: { "--k": tone(k) } }), cellName(name))));
const PAINT_MOST = 6;
const cells = async () => {
  const have = A.datasets.filter(d => d.profile_columns); if (!have.length) return [el("h1", {}, "Single-cell RNA-seq"), el("p", {}, "This build contains no single-cell dataset.")];
  let id = have.find(d => d.id === (askedSet("map", have) ?? store.get("map-set")))?.id || have[0].id, only = null, stage = "", panels = (asked("panels") ?? (store.get("map-view") === "single" ? "yes" : "no")) === "yes" ? "single" : "cells", paint = given.size ? (askedGenes("gene") || []).slice(0, PAINT_MOST) : store.get("paint", []).map(find).filter(i => i !== null), say = "", first = true, named = "";
  view = () => [["map", id], ["stage", stage], ["panels", paint.length ? null : panels === "single"], ["type", paint.length ? null : named], ["samples", hasFlag(data(id)) ? VERSIONS[S.strict ? 1 : 0][0] : null], ...paint.map(i => ["gene", genes[i]])];
  const box = el("div");
  const draw = async () => {
    const d = data(id), m = await mapOf(id), s = { stage: d.samples.id.map(() => ""), ...d.samples }, K = m.classes, stages = [...new Set(m.l?.map(l => s.stage[l]))].sort(), tone = classTone(m), again = () => box.querySelectorAll("canvas").forEach(c => c.repaint());
    if (first) { first = false; if (given.has("type")) { const k = K.findIndex(x => slug(x) === asked("type")); only = k < 0 ? null : k; } if (given.has("stage")) stage = stages.find(x => slug(x) === asked("stage")) || ""; }
    if (!stages.includes(stage)) stage = ""; named = only === null ? "" : K[only];
    const names = classNames(m), sides = m.x ? groups(d, m, stage) : [], many = K.length > 9;
    const side = g => el("div", {}, el("h3", {}, g.name), el("small.soft", {}, `${count(g.own.length, "cell")}, ${count(g.libs, "library", "libraries")}`), everyCell(m, g, tone, only));
    /* One small map per class and group: that class in colour, every other cell in grey. */
    const single = k => el("div", {}, el("h3", {}, el("i.key", { style: { "--k": tone(k) } }), " ", cellName(K[k])), el("div.pairs", {}, sides.map(g => { const mine = g.pts.filter(p => m.c[p[2]] === k);
      return el("div", {}, scatter({ ...frame(m, 2), points: () => mine, labels: { bare: true, aria: `${cellName(K[k])}, ${g.name}` }, onread: p => [el("b", {}, cellName(K[k])), m.libraries[m.l[p[2]]]],
        draw: (c, X, Y, W) => { const r = speck(W, g.own.length), at = p => [X(p[0]), Y(p[1])]; c.globalAlpha = 1; c.fillStyle = css("var(--line)"); dots(c, g.pts.filter(p => m.c[p[2]] !== k).map(at), r); c.globalAlpha = 0.9; c.fillStyle = css(tone(k)); dots(c, mine.map(at), r); c.globalAlpha = 1; } }),
        el("small.soft", {}, `${g.name}: ${g.own.length ? (100 * mine.length / g.own.length).toFixed(1) : 0}%`)); })));
    const total = m.sizes.map(r => r.reduce((a, b) => a + b, 0)), order = s.id.map((_, i) => i).filter(i => ["control", "case"].includes(s.condition[i]) && !(S.strict && flagOf(d, i)) && (!stage || s.stage[i] === stage)).sort((a, b) => (s.treatment?.[a] === "none" ? 0 : 1) - (s.treatment?.[b] === "none" ? 0 : 1) || s.stage[a].localeCompare(s.stage[b]) || (s.condition[a] === "control" ? -1 : 1) - (s.condition[b] === "control" ? -1 : 1));
    const drawnFrom = [...new Set(m.l)].filter(l => !(S.strict && flagOf(d, l)) && (!stage || s.stage[l] === stage)), held = drawnFrom.reduce((n, l) => n + total[l], 0), looks = [tool.number("cell-dot", "Dot size", "dot", 0.25, again, 4), tool.tick("cell-names", "Cell type labels", "names", again)];
    const colourBy = text => { const { found, say: told } = understand(text.split(/[\s,;]+/).filter(Boolean)); paint = found.slice(0, PAINT_MOST); say = told + (found.length > PAINT_MOST ? `Only the first ${PAINT_MOST} genes are shown.` : ""); store.set("paint", paint.map(i => genes[i])); draw(); };
    const typed = el("input", { id: "paint", type: "search", value: paint.map(i => genes[i]).join(" "), placeholder: "SOX2 PAX6", autocapitalize: "characters", spellcheck: "false" });
    const drawn = paint.length && d.cells_by_gene ? await painted(id, paint, stage) : null;
    fill(box,
      el("div.bar", {}, choice("map-set", "Dataset", have.map(h => [h.id, `${h.title} (${h.source})`]), id, v => { id = v; only = null; stage = ""; store.set("map-set", v); draw(); }, ".wide"), stages.length > 1 && choice("stage", "Stage", [["", "All stages"], ...stages.map(t => [t, t.replace(/^D/, "Day ")])], stage, v => { stage = v; draw(); })),
      el("p", {}, d.summary), origin(d),
      d.cells_by_gene && el("form.bar", { onsubmit: e => { e.preventDefault(); colourBy(typed.value); } }, el("label.wide", { for: "paint" }, `Colour by gene expression (up to ${PAINT_MOST} genes)`, typed), el("button", {}, "Show expression"), paint.length ? el("button", { type: "button", onclick: () => colourBy("") }, "Show cell types") : null), say && el("p.flag", { role: "status" }, say),
      m.x && [hasFlag(d) && el("div.bar", {}, quality(draw)), !paint.length && el("div.bar", {}, el("div.chips", { role: "group", "aria-label": "View" }, [["cells", "All cell types"], ["single", "One panel per cell type"]].map(([k, t]) => chip(t, panels === k, () => { panels = k; store.set("map-view", k); draw(); })))),
        el("div.chips", { role: "group", "aria-label": "Highlight a cell type", hidden: paint.length > 0 || panels === "single" }, K.map((name, k) => chip(cellName(name), only === k, () => { only = only === k ? null : k; draw(); }, tone(k)))),
        drawn || [panels === "single" ? figure("UMAP, one panel per cell type", from(d), { tools: looks }, el("div.small", {}, K.map((_, k) => single(k)))) : figure(only === null ? "UMAP coloured by cell type" : `${cellName(K[only])} on the UMAP`, from(d), { tools: looks }, el("div.two.even.maps", {}, sides.map(side))),
          (panels !== "cells" || many) && el("p.note", {}, panels !== "cells" && "Percentage: proportion of the cells shown.", many && " The least abundant cell types share one dark grey.")],
        el("p.note", {}, `${sides.reduce((n, g) => n + g.own.length, 0).toLocaleString("en")} of ${held.toLocaleString("en")} cells shown, ${drawnFrom.length} untreated libraries. Cell type labels are approximate. `, el("a", { href: "#about" }, "Methods"))],
      el("h2", {}, "Cell type composition by library"), el("p.note", {}, "All cells of each library, not tested."),
      figure("Cell type composition by library", from(d), mixKey(K, tone), el("div.rows", {}, order.map(i => el("div.row", {}, el("div", {}, el("b", {}, s.condition[i] === "control" ? "Control" : mutant(d), ` ${nice(s.cell_line?.[i] || "")}`.replace(" unknown", "")), el("small", {}, s.id[i].replace(/^scRNA_seq_/, "").replace(/_RNA$/, ""), s.treatment && !["none", ""].includes(s.treatment[i]) ? `, treated: ${nice(s.treatment[i])}` : "", s.stage[i] && s.stage[i] !== "NA" ? `, ${s.stage[i].replace(/^D/, "day ")}` : "", flagOf(d, i) && `, flagged: ${flagOf(d, i)}`)),
        el("div.stack", { role: "img", "aria-label": K.map((n, k) => `${cellName(n)} ${Math.round(100 * m.sizes[i][k] / total[i])}%`).join(", ") }, K.map((n, k) => { const f = 100 * m.sizes[i][k] / total[i]; return f > 0.4 ? el("i", { style: { "--k": tone(k), width: f + "%", opacity: only === null || only === k ? 1 : 0.2 }, onpointerenter: e => { const b = e.currentTarget.getBoundingClientRect(); hint(b.x + b.width / 2, b.y, el("b", {}, `${f.toFixed(0)}% ${cellName(n)}`), `${m.sizes[i][k].toLocaleString("en")} cells`); }, onpointerleave: unhint }) : null; })),
        el("div.num", {}, only === null ? `${total[i].toLocaleString("en")} cells` : `${(100 * m.sizes[i][only] / total[i]).toFixed(1)}% ${cellName(K[only])}`))))),
      d.limits && [el("h2", {}, "Notes"), limits(d.limits)]);
  };
  await draw();
  return [el("h1", {}, "Single-cell RNA-seq"), box];
};

/* ---------- about ---------- */
const CELL_LABEL = "a cell gets a cell type if at least two of its marker genes are detected. Outside blood and mouse data, one of them must be specific: not expressed in stem cells or, for pluripotent cells, not expressed in neural progenitors. Otherwise the cell is unassigned. In human tissue other than blood, epithelium is recognised only through TFAP2A: it may be missed, and in iPSC cultures about 5% of the cells get this label. Labels are approximate. Differences in proportions between libraries can come from the annotation and are not tested.";
/* ---------- gene set tests ---------- */
/* Computed in advance (enrichment.py), one comparison at a time: over-representation with the settings of the neuroectoderm paper, and camera. The map links sets that share genes. */
const NET = store.get("enrichment", { method: "over", kind: 0, over: { by: "fdr", cut: 0.05 }, camera: { by: "p", cut: 0.05 }, overlap: 0.5, most: 20, merge: 0.7, top: 5, inner: 0 }), METHODS = [["over", "Over-representation"], ["camera", "camera"]], KINDS = ["GO biological process", "Reactome"]; if (!METHODS.some(m => m[0] === NET.method)) NET.method = "over"; if (!KINDS[NET.kind]) NET.kind = 0;
const setUrl = id => id.startsWith("GO:") ? "https://amigo.geneontology.org/amigo/term/" + id : "https://reactome.org/content/detail/" + id;
const geneSets = async () => { const s = await get(base() + "sets.json.gz"); s.genes ??= s.g.map(steps => { let at = 0; return steps.map(v => at += v); }); return s; };
/* Groups of sets joined by enough shared genes, each laid out by itself: linked sets attract, all others repel. Same input, same picture. */
const network = (list, members, least) => {
  const has = list.map(j => new Set(members(j))), links = [], parent = list.map((_, i) => i), root = i => parent[i] === i ? i : parent[i] = root(parent[i]);
  for (let a = 0; a < list.length; a++) for (let b = a + 1; b < list.length; b++) { const [s, t] = has[a].size < has[b].size ? [has[a], has[b]] : [has[b], has[a]]; if (!s.size) continue; let n = 0; for (const g of s) if (t.has(g)) n++;
    if (n && n / s.size >= least) { links.push([a, b, n / s.size]); parent[root(a)] = root(b); } }
  const groups = new Map(); list.forEach((_, i) => { const r = root(i); groups.has(r) ? groups.get(r).push(i) : groups.set(r, [i]); });
  const made = [...groups.values()].map(own => { const at = own.map((_, k) => { const r = 0.6 * Math.sqrt(k), t = k * 2.4; return [r * Math.cos(t), r * Math.sin(t)]; }), where = new Map(own.map((i, k) => [i, k])), pulls = links.filter(l => where.has(l[0])).map(([a, b, v]) => [where.get(a), where.get(b), v]);
    for (let turn = 0, turns = own.length > 1 ? 300 : 0; turn < turns; turn++) { const move = at.map(() => [0, 0]), heat = 0.3 * (1 - turn / turns) + 0.01;
      for (let a = 0; a < at.length; a++) for (let b = a + 1; b < at.length; b++) { const x = at[a][0] - at[b][0], y = at[a][1] - at[b][1], d = Math.max(0.05, Math.hypot(x, y)), f = 1 / (d * d); move[a][0] += x * f; move[a][1] += y * f; move[b][0] -= x * f; move[b][1] -= y * f; }
      for (const [a, b] of pulls) { const x = at[a][0] - at[b][0], y = at[a][1] - at[b][1], d = Math.hypot(x, y); move[a][0] -= x * d; move[a][1] -= y * d; move[b][0] += x * d; move[b][1] += y * d; }
      move.forEach(([x, y], k) => { const d = Math.hypot(x, y) || 1, s = Math.min(heat, d) / d; at[k][0] += x * s; at[k][1] += y * s; }); }
    /* The longer side lies flat. */
    const n = at.length, mx = at.reduce((s, p) => s + p[0], 0) / n, my = at.reduce((s, p) => s + p[1], 0) / n; let xx = 0, yy = 0, xy = 0; for (const [x, y] of at) { xx += (x - mx) ** 2; yy += (y - my) ** 2; xy += (x - mx) * (y - my); }
    const t = -Math.atan2(2 * xy, xx - yy) / 2, flat = at.map(([x, y]) => [(x - mx) * Math.cos(t) - (y - my) * Math.sin(t), (x - mx) * Math.sin(t) + (y - my) * Math.cos(t)]), lo = [0, 1].map(k => Math.min(...flat.map(p => p[k]))), hi = [0, 1].map(k => Math.max(...flat.map(p => p[k])));
    return { own, at: flat.map(p => [p[0] - lo[0], p[1] - lo[1]]), w: hi[0] - lo[0], h: hi[1] - lo[1] }; });
  return { links, groups: made.sort((a, b) => b.own.length - a.own.length || a.own[0] - b.own[0]) };
};
/* The groups in rows, each under the name of its set with the lowest p-value. The height follows from the width. */
const netCanvas = ({ net, name, size, tone, strong, aria, onread }) => {
  const canvas = el("canvas", { role: "img", "aria-label": aria }), g = canvas.getContext("2d"), EDGE = 16, HEAD = 24, ruler = document.createElement("canvas").getContext("2d"); let W = 0, spots = [];
  const cutTo = (g, t, room) => { if (g.measureText(t).width <= room) return t; while (t.length > 4 && g.measureText(t + "…").width > room) t = t.slice(0, -1); return t.trimEnd() + "…"; };
  const arrange = W => { ruler.font = "600 13px system-ui,sans-serif"; const unit = W < 620 ? 30 : 38, room = W - 8; let x = 0, y = 0, row = 0; const at = [], heads = [];
    for (const o of net.groups) { const k = Math.min(unit, (room - 2 * EDGE) / Math.max(o.w, 0.01)), t = cutTo(ruler, name(o.own[0]), Math.min(room, W < 620 ? room : 330)), w = Math.max(o.w * k + 2 * EDGE, ruler.measureText(t).width + 18), h = o.h * k + 2 * EDGE + HEAD;
      if (x && x + w > room) { x = 0; y += row + 6; row = 0; } heads.push([t, x + 4, y + 16]); o.own.forEach((i, j) => { at[i] = [x + EDGE + o.at[j][0] * k, y + HEAD + EDGE + o.at[j][1] * k]; }); x += w; row = Math.max(row, h); }
    return { at, heads, tall: y + row + 6 }; };
  const tall = w => arrange(w).tall, radius = i => Math.max(3.5, Math.min(13, 1.15 * Math.sqrt(size(i)))) * Math.sqrt(LOOK.dot);
  const drawOn = (g, W, H) => { const { at, heads } = arrange(W), ink = css("var(--ink)"); g.clearRect(0, 0, W, H);
    g.strokeStyle = css("var(--axis)"); for (const [a, b, v] of net.links) { g.lineWidth = 0.6 + 2 * v * v; g.beginPath(); g.moveTo(...at[a]); g.lineTo(...at[b]); g.stroke(); }
    at.forEach(([x, y], i) => { g.fillStyle = tone(i); dot(g, x, y, radius(i)); g.lineWidth = strong(i) ? 2.5 : 1; g.strokeStyle = strong(i) ? ink : css("var(--bg)"); g.beginPath(); g.arc(x, y, radius(i), 0, 7); g.stroke(); });
    g.font = "600 13px system-ui,sans-serif"; g.textAlign = "left"; g.lineJoin = "round"; for (const [t, x, y] of heads) { g.fillStyle = ink; g.fillText(t, x, y); }
    if (NET.inner) { const first = new Set(net.groups.map(o => o.own[0])), more = at.map((p, i) => [i, p]).filter(([i]) => !first.has(i)).slice(0, NET.inner); label(g, W, H, [], more.map(([i, [x, y]]) => [name(i).length > 34 ? name(i).slice(0, 33) + "…" : name(i), x + radius(i) - 3, y])); }
    if (!paper) spots = at; };
  const paint = () => { W = canvas.clientWidth; if (!W) return; const H = tall(W), r = Math.min(devicePixelRatio || 1, 3); canvas.style.height = H + "px"; canvas.width = W * r; canvas.height = H * r; g.setTransform(r, 0, 0, r, 0, 0); drawOn(g, W, H); };
  const read = e => { const b = canvas.getBoundingClientRect(); let best = -1, d = 22 * 22; spots.forEach(([x, y], i) => { const q = (x - e.clientX + b.x) ** 2 + (y - e.clientY + b.y) ** 2; if (q < d) { d = q; best = i; } }); best >= 0 ? hint(b.x + spots[best][0], b.y + spots[best][1], ...onread(best)) : unhint(); };
  canvas.addEventListener("click", read); canvas.addEventListener("pointermove", e => e.pointerType === "mouse" && read(e));
  new ResizeObserver(() => { if (canvas.clientWidth !== W) paint(); }).observe(canvas); new MutationObserver(paint).observe(document.documentElement, { attributes: true, attributeFilter: ["data-look"] });
  return Object.assign(canvas, { drawOn, tall, repaint: () => { if (W) paint(); } });
};
/* The sets from the lowest p-value down, without those that share nearly all their genes with one already taken, in the same direction. */
const distinct = (list, members, way, least, most) => { const kept = []; for (const j of list) { if (kept.length >= most) break; const own = members(j), alike = o => { if (o.way !== way(j)) return false; let n = 0; for (const g of own) if (o.has.has(g)) n++; return n && n / (o.has.size + own.length - n) >= least; }; if (!kept.some(alike)) kept.push({ j, way: way(j), has: new Set(own) }); } return kept.map(o => o.j); };
/* One row per set: enrichment to the right for genes higher in mutant, to the left for lower, the number of genes in the dot. */
const termCanvas = ({ rows, aria, onread }) => {
  const canvas = el("canvas", { role: "img", "aria-label": aria }), g = canvas.getContext("2d"), HEAD = 8, FOOT = 46, R = 13; let W = 0, spots = [];
  const slim = w => w < 620, step = w => slim(w) ? 52 : 32, tall = w => HEAD + rows.length * step(w) + FOOT;
  const drawOn = (g, W, H) => { const s = slim(W), h = step(W), L = s ? 8 : Math.min(400, W * 0.42), E = W - 78, ink = css("var(--ink)"), soft = css("var(--soft)"), line = css("var(--line)"), all = rows.flatMap(r => r.dots), far = Math.max(1, ...all.map(d => Math.abs(d.x))), lo = all.some(d => d.x < 0) ? -far : 0, hi = all.some(d => d.x > 0) ? far : 0, X = v => L + R + 6 + (E - L - 2 * R - 12) * (v - lo) / (hi - lo || 1), base = HEAD + rows.length * h, unit = far > 6 ? 2 : 1, now = [];
    g.clearRect(0, 0, W, H); g.font = "13px system-ui,sans-serif"; g.lineWidth = 1; g.textAlign = "center";
    for (let v = Math.ceil(lo / unit) * unit; v <= hi; v += unit) { g.strokeStyle = v ? line : css("var(--axis)"); g.beginPath(); g.moveTo(X(v), HEAD); g.lineTo(X(v), base); g.stroke(); g.fillStyle = soft; g.fillText(String(Math.abs(v)), X(v), base + 16); }
    g.fillText("log2 enrichment", (L + E) / 2, base + 36); g.textAlign = "right"; g.fillText("FDR", W - 4, base + 16);
    rows.forEach((r, k) => { const y = HEAD + k * h, mid = s ? y + 34 : y + h / 2, room = s ? W - 12 : L - 12; g.font = "13px system-ui,sans-serif"; let n = r.name; while (g.measureText(n).width > room && n.length > 8) n = n.replace(/…$/, "").slice(0, -1).trimEnd() + "…"; g.textAlign = s ? "left" : "right"; g.fillStyle = ink; g.fillText(n, s ? 4 : L - 8, s ? y + 14 : mid + 4);
      r.dots.forEach((d, i) => { const x = X(d.x); g.fillStyle = d.x < 0 ? LOOK.down : LOOK.up; dot(g, x, mid, R * Math.sqrt(LOOK.dot)); g.fillStyle = "#fff"; g.font = "600 12px system-ui,sans-serif"; g.textAlign = "center"; g.fillText(String(d.n), x, mid + 4); now.push([x, mid, d.j]); });
      g.font = "13px system-ui,sans-serif"; g.textAlign = "right"; g.fillStyle = soft; g.fillText(pv(Math.min(...r.dots.map(d => d.q))), W - 4, mid + 4); });
    if (!paper) spots = now; };
  const paint = () => { W = canvas.clientWidth; if (!W) return; const H = tall(W), r = Math.min(devicePixelRatio || 1, 3); canvas.style.height = H + "px"; canvas.width = W * r; canvas.height = H * r; g.setTransform(r, 0, 0, r, 0, 0); drawOn(g, W, H); };
  const read = e => { const b = canvas.getBoundingClientRect(), x = e.clientX - b.x, y = e.clientY - b.y, hit = spots.find(s => Math.hypot(s[0] - x, s[1] - y) < 20); hit ? hint(b.x + hit[0], b.y + hit[1], ...onread(hit[2])) : unhint(); };
  canvas.addEventListener("click", read); canvas.addEventListener("pointermove", e => e.pointerType === "mouse" && read(e));
  new ResizeObserver(() => { if (canvas.clientWidth !== W) paint(); }).observe(canvas); new MutationObserver(paint).observe(document.documentElement, { attributes: true, attributeFilter: ["data-look"] });
  return Object.assign(canvas, { drawOn, tall, repaint: () => { if (W) paint(); } });
};
const enrichmentPage = async rest => {
  const given = A.contrasts.findIndex(c => slug(c.id) === rest), n = A.enriched.includes(given) ? given : A.enriched.find(k => A.contrasts[k].id === A.enriched_first) ?? A.enriched[0], c = A.contrasts[n], d = data(c.dataset), all = await geneSets(), box = el("div"), inside = el("div", { tabindex: -1 }); let text = "", limit = 25, opened = null;
  if (KINDS[["go", "reactome"].indexOf(asked("sets"))]) NET.kind = ["go", "reactome"].indexOf(asked("sets")); if (METHODS.some(m => m[0] === asked("method"))) NET.method = asked("method"); if (["p", "fdr"].includes(asked("by"))) NET[NET.method].by = asked("by"); if (askedNumber("cut") !== null) NET[NET.method].cut = askedNumber("cut"); for (const k of ["overlap", "most", "merge", "top"]) if (askedNumber(k) !== null) NET[k] = askedNumber(k);
  view = () => [["method", NET.method], ["sets", ["go", "reactome"][NET.kind]], ["by", NET[NET.method].by], ["cut", NET[NET.method].cut], ["top", NET.method === "over" ? NET.top : null], ["overlap", NET.overlap], ["most", NET.most], ["merge", NET.merge], ["samples", c.both ? VERSIONS[S.strict ? 1 : 0][0] : null]];
  const set = (k, v) => { ["by", "cut"].includes(k) ? NET[NET.method][k] = v : NET[k] = v; store.set("enrichment", NET); draw(); };
  const draw = async () => {
    const chosen = c.both && c.replicated_unflagged && S.strict, over = NET.method === "over", { by, cut } = NET[NET.method], [t, r] = await Promise.all([get(`${base()}${over ? "over" : "enrichment"}/${n}${chosen ? "-unflagged" : ""}.json.gz`), load(n, chosen)]), own = t.s.map((_, j) => j).filter(j => all.c[t.s[j]] === NET.kind), at = new Map(r.g.map((g, j) => [g, j]));
    const name = j => all.name[t.s[j]], genesOf = j => all.genes[t.s[j]].filter(g => at.has(g)), way = j => t.d[j] > 0 ? "higher in mutant" : "lower in mutant", passes = own.filter(j => t.q[j] < 0.05).length, below = own.filter(j => t.p[j] < 0.05).length, sets = v => `${v.toLocaleString("en")} ${v === 1 ? "set" : "sets"}`;
    const hit = own.filter(j => (by === "p" ? t.p[j] : t.q[j]) < cut), one = (list, most) => distinct(list, j => all.genes[t.s[j]], j => t.d[j], NET.merge, most), shown = one(hit, Math.max(1, Math.min(200, NET.most))), net = network(shown, genesOf, NET.overlap), rule = `${by === "p" ? "unadjusted p" : "FDR"} < ${cut}`;
    const listed = g => over && Math.abs(r.l[at.get(g)]) > 1000 && r.q[at.get(g)] !== null && r.q[at.get(g)] < 0.05, lists = over ? t.g[NET.kind] : null, log2e = j => Math.log2(t.k[j] / lists[t.d[j] > 0 ? 0 : 1] / (t.n[j] / t.b[NET.kind])) * t.d[j];
    const leading = over ? [1, -1].flatMap(w => one(hit.filter(j => t.d[j] === w), Math.max(1, Math.min(50, NET.top)))) : [], terms = [...new Set(leading.map(j => t.s[j]))].map(s => ({ name: all.name[s], dots: hit.filter(j => t.s[j] === s).map(j => ({ j, x: log2e(j), n: t.k[j], q: t.q[j] })) }));
    const show = j => { opened = j; unhint(); list(); inside.scrollIntoView({ block: "nearest" }); inside.focus({ preventScroll: true }); };
    const list = () => { if (opened === null) return fill(inside); const found = genesOf(opened).filter(g => !over || listed(g) && Math.sign(r.l[at.get(g)]) === t.d[opened]).sort((a, b) => t.d[opened] * (r.l[at.get(b)] - r.l[at.get(a)])), strongest = [...found].sort((a, b) => Math.abs(r.l[at.get(b)]) - Math.abs(r.l[at.get(a)])).slice(0, GENES);
      fill(inside, el("h3", {}, `Genes of "${name(opened)}"`), el("p.note", {}, `${over ? `${t.k[opened]} ${t.d[opened] > 0 ? "higher" : "lower"} genes of this set pass the cut-offs${found.length < t.k[opened] ? `, ${found.length} of them have a result in the portal` : ""}` : `${found.length} of ${t.n[opened]} tested genes have a result in the portal`}. Sorted by log2 fold change.`), el("div.bar", {}, copy("Copy the gene symbols", () => found.map(g => genes[g]).join("\n")), el("a.button", { href: "#heatmap-" + strongest.map(g => slug(genes[g])).join("---") }, found.length > GENES ? `Sample heatmap of the ${GENES} largest changes` : "Sample heatmap")),
        el("div.scroll.inset", {}, el("table", {}, el("thead", {}, el("tr", {}, ["Gene", "log2 FC", "FDR", "p"].map(x => el("th", {}, x)))), el("tbody", {}, found.map(g => { const j = at.get(g); return el("tr", {}, el("td", {}, el("a", { href: "#gene-" + slug(genes[g]) }, genes[g])), el("td", {}, fc(r.l[j] / 1000)), el("td", {}, pv(r.q[j])), el("td", {}, pv(r.p[j]))); }))))); };
    const about = j => [el("b", {}, name(j)), el("div", {}, over ? `${t.k[j]} of ${t.n[j]} genes ${way(j)}` : `${way(j)}, ${t.n[j]} genes`), el("div", {}, `p ${pv(t.p[j])}, FDR ${pv(t.q[j])}`), el("button.link", { type: "button", onclick: () => show(j) }, "Genes"), " ", el("a", { href: setUrl(all.id[t.s[j]]), target: "_blank", rel: "noopener" }, all.id[t.s[j]])];
    const again = () => { plot?.repaint(); chart?.repaint(); }, plot = shown.length ? netCanvas({ net, name: i => name(shown[i]), size: i => t.n[shown[i]], tone: i => t.d[shown[i]] > 0 ? LOOK.up : LOOK.down, strong: i => t.q[shown[i]] < 0.05, aria: `Enrichment map of ${shown.length} gene sets in ${net.groups.length} groups. The table below has the values.`,
      onread: i => about(shown[i]) }) : null, chart = terms.length ? termCanvas({ rows: terms, aria: `Over-representation: ${terms.length} gene sets. The table below has the values.`, onread: about }) : null;
    const table = el("div"), rows = () => { const q = text.toUpperCase(), found = own.filter(j => !q || name(j).toUpperCase().includes(q) || all.id[t.s[j]].toUpperCase() === q);
      fill(table, found.length ? el("div.scroll", {}, el("table.sets", {}, el("thead", {}, el("tr", {}, ["Gene set", "Direction", "Genes", over && "Enrichment", "p", "FDR", ""].filter(x => x !== false).map(x => el("th", {}, x)))), el("tbody", {}, found.slice(0, limit).map(j => el("tr", {}, el("td.w", {}, el("a", { href: setUrl(all.id[t.s[j]]), target: "_blank", rel: "noopener" }, name(j))), el("td", {}, t.d[j] > 0 ? "higher" : "lower"), el("td", {}, over ? `${t.k[j]} of ${t.n[j]}` : t.n[j]), over && el("td", {}, (2 ** Math.abs(log2e(j))).toFixed(1)), el("td", {}, pv(t.p[j])), el("td", {}, pv(t.q[j])), el("td", {}, el("button.link", { type: "button", "aria-label": "Genes of " + name(j), onclick: () => show(j) }, "Show genes"))))))) : el("p.soft", {}, "No gene set with that name was tested here."),
        found.length > limit && el("div.bar", {}, el("button", { type: "button", onclick: () => { limit += 50; rows(); } }, `Show more of ${found.length.toLocaleString("en")}`))); };
    rows(); list();
    const tsv = () => over ? ["id\tname\tcollection\tdirection\tgenes_found\tgenes_in_set\tgenes_in_list\tbackground\tpvalue\tFDR", ...t.s.map((s, j) => [all.id[s], all.name[s], KINDS[all.c[s]], t.d[j] > 0 ? "higher" : "lower", t.k[j], t.n[j], t.g[all.c[s]][t.d[j] > 0 ? 0 : 1], t.b[all.c[s]], t.p[j], t.q[j]].join("\t"))].join("\n") : ["id\tname\tcollection\tdirection\tgenes\tpvalue\tFDR", ...t.s.map((s, j) => [all.id[s], all.name[s], KINDS[all.c[s]], t.d[j] > 0 ? "higher" : "lower", t.n[j], t.p[j], t.q[j]].join("\t"))].join("\n");
    const some = w => own.filter(j => t.d[j] === w && t.q[j] < 0.05).length, lowest = own.length ? pv(Math.min(...own.map(j => t.q[j]))) : null;
    fill(box, el("div.bar", {}, el("div.chips", { role: "group", "aria-label": "Method" }, METHODS.map(([k, x]) => chip(x, NET.method === k, () => { opened = null; limit = 25; set("method", k); })))),
      over ? [el("p.lead", {}, `${sets(some(1))} among ${lists[0].toLocaleString("en")} annotated genes higher in mutant, ${sets(some(-1))} among ${lists[1].toLocaleString("en")} lower, at FDR < 0.05.`), el("p.note", {}, "Genes: FDR < 0.05 and |log2 fold change| > 1, the cut-offs of ", el("a", { href: "https://doi.org/10.1186/s13148-026-02284-w" }, "Danvin et al. 2026"), `, same for every comparison. Background: ${t.b[NET.kind].toLocaleString("en")} tested genes with an annotation.`)]
        : [el("p.lead", {}, `${passes ? sets(passes) : "No gene set"} at FDR < 0.05, of ${own.length.toLocaleString("en")} tested.${passes ? "" : ` Lowest FDR: ${lowest}.`}`), el("p.note", {}, `${sets(below)} at unadjusted p < 0.05; about ${Math.round(own.length * 0.05)} expected on average by chance.`)],
      el("p.note", {}, "Exploratory. Over-representation asks whether the genes that pass the cut-offs are found in a set more often than expected, and treats genes as independent. camera asks whether the genes of a set change more than the other genes, and allows for genes that vary together. A set can pass one and not the other.", over && " With shuffled labels in three patient datasets, over-representation finds a set at FDR < 0.05 in 20 to 37 of 50 tries, camera in at most 1."),
      el("div.bar", {}, el("div.chips", { role: "group", "aria-label": "Gene sets" }, KINDS.map((k, i) => chip(k, NET.kind === i, () => { opened = null; limit = 25; set("kind", i); }))), c.both && c.replicated_unflagged && quality(() => { opened = null; draw(); })), c.both && !c.replicated_unflagged && el("p.note", {}, `${Evidence.flags(c)}. Not tested without flagged samples: too few replicates.`),
      over && [el("h2", {}, "Sets with the lowest p-values"), el("div.bar", {}, number("net-top", "Sets per direction", NET.top, 1, v => set("top", Math.max(1, Math.min(50, Math.round(v)))))),
        chart ? figure(`${c.title}: ${KINDS[NET.kind]}, over-representation, ${rule}`, from(d), { tools: [tool.number("net-size", "Dot size", "dot", 0.25, again, 4), tool.tone("net-high", "Higher", "up", draw), tool.tone("net-low", "Lower", "down", draw)] },
          el("div.legend.note", {}, el("span", {}, el("i.key", { style: { "--k": LOOK.up } }), "higher in mutant"), el("span", {}, el("i.key", { style: { "--k": LOOK.down } }), "lower in mutant"), el("span", {}, "number: genes found in the set")), chart) : el("p.soft", {}, `No gene set with ${rule}.`)],
      el("h2", {}, "Enrichment map"), el("div.bar", {}, choice("net-by", "Sets by", [["p", "Unadjusted p"], ["fdr", "FDR"]], by, v => set("by", v)), number("net-cut", "Threshold", cut, 0.01, v => set("cut", v)), number("net-overlap", "Minimum overlap", NET.overlap, 0.05, v => set("overlap", Math.min(1, v) || 0.01)), number("net-most", "Most sets shown", NET.most, 10, v => set("most", Math.max(1, Math.min(200, Math.round(v))))), number("net-merge", "Merge above", NET.merge, 0.05, v => set("merge", Math.max(0.05, v)))),
      plot ? figure(`${c.title}: ${KINDS[NET.kind]}, ${rule}${by === "p" && !passes ? " (none at FDR < 0.05)" : ""}`, from(d), { tools: [tool.number("net-dot", "Dot size", "dot", 0.25, again, 4), number("net-inner", "More names", NET.inner, 5, v => { NET.inner = Math.round(v); store.set("enrichment", NET); again(); }), tool.tone("net-up", "Higher", "up", draw), tool.tone("net-down", "Lower", "down", draw)] },
        el("div.legend.note", {}, el("span", {}, el("i.key", { style: { "--k": LOOK.up } }), "higher in mutant"), el("span", {}, el("i.key", { style: { "--k": LOOK.down } }), "lower in mutant"), passes ? el("span", {}, "outlined: FDR < 0.05") : null, el("span", {}, "dot size: genes in the set"), el("span", {}, `line: shared genes ≥ ${Math.round(NET.overlap * 100)}% of the smaller set`)), plot) : el("p.soft", {}, `No gene set with ${rule}.`),
      plot && el("p.note", {}, `${hit.length > shown.length ? `${shown.length} of ${hit.length.toLocaleString("en")} sets with ${rule}: the lowest p-values, near-identical sets merged. ` : ""}Each group carries the name of its set with the lowest p-value.`),
      inside, el("h2", {}, "All gene sets"), el("div.bar", {}, el("label.wide", { for: "set-filter" }, "Find a gene set", el("input", { id: "set-filter", type: "search", value: text, oninput: e => { text = e.target.value.trim(); limit = 25; rows(); } })), !d.held && saveTable(`${c.id}${chosen ? ".unflagged" : ""}.${over ? "over_representation" : "camera"}.tsv`, "Download this table", tsv)), table);
  };
  await draw();
  return [el("p.note", {}, el("a", { href: "#result-" + slug(c.id) }, "Genes of this comparison")), el("h1", {}, "Gene set enrichment"), c.note && el("p.flag", {}, c.note), el("div.bar", {}, byTissue("net-of", "Comparison", n, k => { followed = true; location.hash = here("enrichment-" + slug(A.contrasts[k].id)); }, k => A.enriched.includes(k))),
    el("p", {}, `${c.title}: ${versus(c)}. `, c.warning && `QC note: ${c.warning}. `, Evidence.related(c)), origin(d), box,
    el("p.note", {}, "One comparison at a time, GO biological process and Reactome separately. ", el("a", { href: "#about" }, "Methods"), ".")];
};

const about = async () => [el("h1", {}, "Methods and definitions"),
  el("h2", {}, "Data processing"), el("p", {}, A.organism === "Mus musculus" ? "All mouse datasets are single-cell studies and use the counts their authors deposited. Counts were summed per mouse, or per pooled library where mice were pooled, and per annotated cell type." : "Where raw reads were available, every sample was requantified with one method (salmon,  GRCh38, GENCODE 47). Single-cell studies, and the bulk organoid series, use the counts their authors deposited. Each dataset page says which."),
  el("p", {}, A.organism === "Mus musculus" ? "Fold changes with p-values come from DESeq2, for comparisons with three or more mice per group. For cell types, the FDR is adjusted over all cell types tested in the same age group. With fewer mice, only a fold change is given." : "Fold changes with p-values come from DESeq2. Where a group has several donors, lines or clones, they are the replicates, and the samples of each were summed first. Where a group has a single line with several cultures, the cultures are the replicates, and the comparison says so. With one line per group, a test shows a difference between the two lines: it does not separate the effect of the mutation from other differences between them. For a donor or clone sequenced in several batches, one batch was used. Without replicates in both groups, only a fold change is given."),
  el("ul.limits", {}, ["Quality control: outlier samples are flagged and retained. Every comparison that includes some also has results without them. Intersections use all retained samples.",
    "Confidence intervals are not adjusted for multiple testing.",
    "Sample heatmap: log2 CPM of a sample minus the mean log2 CPM of its controls, from the same study, cell type, stage and treatment. Controls of the same batch are used if there are at least two. Flagged controls count unless flagged samples are left out. With few controls, this reference is uncertain.",
    "Intersections: the number expected by chance is the mean overlap of random lists of the same sizes, drawn from the genes measured in all chosen comparisons. No p-value is given, because co-expressed genes are not independent. List sizes depend on sample number and sequencing depth.",
    A.enriched?.length && "Over-representation, exploratory: hypergeometric test with the settings of Danvin et al. 2026 (neuroectoderm), applied to every comparison. Genes with FDR < 0.05 and |log2 fold change| > 1, higher and lower apart. Background: all tested genes with an annotation. Sets of 10 to 500 of these genes. FDR: Benjamini-Hochberg over the sets with at least one gene of the list, per direction and collection, so a list of very few genes can pass with one gene. Genes are treated as independent, which they are not: with shuffled case and control labels in three patient datasets, at least one GO set passes FDR < 0.05 in 31 to 37 of 50 shuffles, and at least one Reactome set in 20 to 36.",
    A.enriched?.length && "camera (limma), exploratory: a gene set test which estimates from the samples how strongly the genes of a set vary together. Sets of 15 to 500 tested genes, without the mutated gene. Direction: relative to all other genes. FDR: Benjamini-Hochberg within one comparison and one collection. With few replicates it detects only large shifts. In patient fibroblasts with shuffled case and control labels, GSEA called sets significant at FDR < 0.05 in 50 of 50 shuffles, camera in one at most, so GSEA p-values are not shown.",
    A.enriched?.length && "Enrichment map: overlap is the number of shared genes divided by the size of the smaller set. Near-identical sets: same direction, and shared genes at least 70% of the genes in either (adjustable). The set with the lowest p-value is kept; the table has all of them.",
    "UMAPs: untreated libraries without predicted doublets. Larger libraries were randomly downsampled to the same number of cells."].filter(Boolean).map(t => el("li", {}, t))),
  A.enriched?.length && el("p", {}, "Gene sets: ", el("a", { href: "https://doi.org/10.5281/zenodo.25857526" }, "Gene Ontology, release 2026-12-25"), " (CC BY 4.0; all evidence codes, genes also counted in parent terms) and ", el("a", { href: "https://reactome.org" }, "Reactome 99"), ` (CC0${A.organism === "Mus musculus" ? "; mouse pathways are inferred from human ones" : ""}).`),
  el("p", {}, el("a", { href: "#download" }, "Download the data")),
  el("h2", {}, "Definitions"), el("ul.limits", {}, [["log2 fold change", "log2 of the expression ratio mutant to control. 1: twofold higher, −1: twofold lower, 0: no difference."], ["95% CI", "confidence interval of the log2 fold change: estimate ± 1.96 standard errors."], ["FDR", "false discovery rate, from Benjamini-Hochberg adjusted p-values. The adjustment covers all genes that pass the expression filter of a comparison" + (A.organism === "Mus musculus" ? ", and for cell types all cell types tested in the same age group" : "") + ". The threshold is set by the user."], ["System", A.organism === "Mus musculus" ? "comparisons that " + kinship() + "." : "comparisons that " + kinship() + ". The two studies of patient fibroblasts are grouped by tissue. A system is counted once."], ["Log2 CPM", "log2 of counts per million plus 1."], ["Replicates", (A.organism === "Mus musculus" ? "the mice of a group." : "the donors, lines or clones of a group, or the cultures of its line if it has only one. Each comparison states which.") + " A comparison is tested if both groups have at least " + (A.organism === "Mus musculus" ? "three." : "two.")], ["KO, het, patient", "KO: knockout, no functional copy of the gene. Het: one of two copies is mutated. Patient: a person with Kabuki syndrome, or cells made from them."], ["UTY", "a relative of KDM6A on the Y chromosome. It is not a known cause of Kabuki syndrome."], ["iPSC", "induced pluripotent stem cells, reprogrammed from skin or blood cells. They can be differentiated into other cell types, such as neurons."], ["Neural crest", "embryonic cells that form much of the face and part of the heart."], ["Organoid", "a three-dimensional tissue culture grown from stem cells."], ["KDM6B", "a relative of KDM6A. It is not a known cause of Kabuki syndrome. Models without it are included for comparison and are not counted for KDM6A."], ["Lymphoblastoid line", "B cells of one person, immortalised in culture."], ["Cell type annotation", CELL_LABEL], ["HN4, H9, H1, HUES8, BJFF, SEES3, WTC11, MAN7", "names of cell lines."], ["Pseudobulk", "counts of single cells summed per library, or per library and cell type."], ["UMAP", "two-dimensional embedding of single cells by gene expression. Distances between distant groups have no direct meaning."], ["Library", "the cDNA of one sample or single-cell capture, prepared and sequenced together."], ["Mapping rate, mitochondrial fraction", "the percentage of reads assigned to the transcriptome, and the percentage of counts from mitochondrial genes."]].map(([t, x]) => el("li", {}, el("b", {}, t + ": "), x))),
  el("h2", {}, "Not included"), el("ul.limits", {}, [`Genes without a gene symbol, and genes with a mean count below ${A.min_mean} in every comparison.`, "Chromatin data (ATAC-seq, ChIP-seq, CUT&RUN).", A.species.length > 1 ? "Cross-species integration. Each species has its own section, genes and comparisons." : null, "An integrated expression matrix across studies. Study is confounded with cell type and protocol."].filter(Boolean).map(t => el("li", {}, t))),
  el("h2", {}, "Donor information"), el("p", {}, "The atlas holds no names, birth dates or addresses. Donors appear under the codes that the original studies made public, with their sex, cell type and diagnosis group. " + (A.private_build ? "For some, the source also gives the exact gene change or a family link, and that is shown here too, until the public version." : "The exact gene change of a patient and family links between donors are left out here. A few sample names were replaced for this reason; the accession numbers lead to the source records.") + " Patients usually have one altered copy of KMT2D; one has an altered KDM6A. Edited cell lines were changed in a laboratory, often in both copies, so they are not patients."),
  el("h2", {}, "Information for patients and families"), el("p", {}, RESEARCH + " For questions about a child or a relative, please ask your genetics team."),
  el("h2", {}, "Author"), people(), el("p.note", {}, `${A.version ? `Version ${A.version}, built` : "Built"} on ${A.built}, with ${count(new Set(A.datasets.map(d => d.source)).size, "study", "studies")}.`)];

/* ---------- search ---------- */
const box = $("#gene-search"), list = $("#suggest"); let at = -1;
const matches = q => { const Q = q.toUpperCase(), a = [], b = []; for (let i = 0; i < upper.length && a.length < 8; i++) { if (upper[i] === Q) a.unshift(i); else if (upper[i].startsWith(Q)) a.push(i); else if (b.length < 8 && upper[i].includes(Q)) b.push(i); } return [...a, ...b].slice(0, 8); };
const go = i => { list.hidden = true; box.value = ""; box.blur(); followed = true; location.hash = here("gene-" + slug(genes[i])); };
const option = (i, note) => el("li", { role: "option", id: "option-" + i, onpointerdown: e => { e.preventDefault(); go(i); } }, genes[i], note && el("small.soft", {}, " " + note));
const offers = q => { const old = known(q) === null ? formerly(q) : [], m = matches(q).filter(i => !old.includes(i)); return [...old.map(i => [i, `formerly ${q.toUpperCase()}`]), ...m.map(i => [i])]; };
const show = open => { list.hidden = !open; box.setAttribute("aria-expanded", String(open)); if (!open) box.removeAttribute("aria-activedescendant"); };
const absentGene = q => /^ENS[A-Z]*\d/i.test(q) ? "Please search by gene name, for example SOX2. Ensembl numbers are in the downloads." : `${q.toUpperCase()} is not in this atlas. It may have too few reads here, or another official name.`;
const offer = (q, sure) => { const m = offers(q); at = -1; fill(list, sure && known(q) === null && !formerly(q).length ? el("li.soft", { role: "presentation" }, absentGene(q), m.length ? " Similar names:" : "") : null, m.length ? m.map(([i, n]) => option(i, n)) : sure ? null : el("li.soft", { role: "presentation" }, "No gene with that name")); show(true); };
box.addEventListener("input", () => { const q = box.value.trim(); if (!q || !upper) return show(false); offer(q, false); });
box.addEventListener("keydown", e => { const items = [...list.querySelectorAll("[role=option]")]; if (e.key === "Escape") show(false); if (e.key !== "ArrowDown" && e.key !== "ArrowUp" || list.hidden || !items.length) return; e.preventDefault(); at = at < 0 && e.key === "ArrowUp" ? items.length - 1 : (at + (e.key === "ArrowDown" ? 1 : -1) + items.length) % items.length; items.forEach((n, i) => n.setAttribute("aria-selected", String(i === at))); box.setAttribute("aria-activedescendant", items[at].id); });
box.addEventListener("blur", () => show(false));
$("#search").addEventListener("submit", e => { e.preventDefault(); const q = box.value.trim(); if (!upper || !q) return; if (at >= 0 && !list.hidden) return go(+list.querySelectorAll("[role=option]")[at].id.slice(7)); const i = find(q); i === null ? offer(q, true) : go(i); });

/* ---------- routes ---------- */
let routed = false; const searching = $("#search");
/* Going back lands where the reader was; following a link starts at the top. */
history.scrollRestoration = "manual";
const places = new Map(); let turns = 0, was = "", followed = false, target = "";
addEventListener("scroll", () => { if (was === location.hash) places.set(was, scrollY); }, { passive: true });
addEventListener("click", e => { if (e.target.closest("a[href^='#']")) followed = !e.target.closest("[data-back]"); }, true);
/* After a release, a page that is still open or kept by the browser belongs to the one before. It reloads once. */
const renewed = async () => { if (!RELEASE) return false; try { const now = (await (await fetch("data/release.json", { cache: "no-store" })).json()).release; if (now === RELEASE || sessionStorage.getItem("kabuki-renewed") === now) return false; sessionStorage.setItem("kabuki-renewed", now); location.reload(); return true; } catch { return false; } };
const failure = e => { view = null; console.error(e); return [el("h1", {}, "This page did not load"), el("p", {}, "Check your connection and reload. If that does not help, reset the settings that this site keeps in your browser."),
  el("div.bar", {}, el("button", { type: "button", onclick: () => location.reload() }, "Reload"), el("button", { type: "button", onclick: () => { store.clear(); history.replaceState(null, "", "#" + Evidence.unpack(decodeURIComponent(location.hash.slice(1)))[0]); location.reload(); } }, "Reset settings")), el("p.note", {}, String(e?.message || e))]; };
/* A control that fails says so, instead of leaving the page as it was. */
addEventListener("unhandledrejection", async e => { if (A && !(await renewed())) main.replaceChildren(...failure(e.reason)); });
const route = async () => {
  const turn = ++turns, back = followed ? 0 : places.get(location.hash) || 0; followed = false; was = ""; unhint(); const [path, state] = Evidence.unpack(decodeURIComponent(location.hash.slice(1))), full = path || "home", key = species.find(x => x.key && (full === x.key || full.startsWith(x.key + "-")))?.key || ""; if (key !== section) await enter(key);
  given = state; view = null; adopt();
  const h = (key ? full.slice(key.length + 1) : full) || "home", [kind] = h.split("-"), rest = h.slice(kind.length + 1); let page, title = "";
  if (kind === "gene") { const i = linked(rest); if (i >= 0) { page = () => genePage(i); title = genes[i]; if (slug(genes[i]) !== rest) history.replaceState(null, "", here("gene-" + slug(genes[i])) + (state.size ? location.hash.slice(location.hash.lastIndexOf("----")) : "")); }
    else if (formerly(rest).length) { const now = formerly(rest); title = rest.toUpperCase(); page = async () => [el("h1", {}, title), el("p", {}, `${title} is an old name of more than one gene. Choose the one you mean:`), el("ul.plain", {}, now.map(k => el("li", {}, el("a", { href: "#gene-" + slug(genes[k]) + Evidence.pack([...state].flatMap(([n, l]) => l.map(v => [n, v]))) }, genes[k]))))]; } }
  else if (kind === "dataset") { const d = A.datasets.find(x => slug(x.id) === rest); if (d) { page = () => datasetPage(d); title = d.title; } }
  else if (kind === "result") { const n = A.contrasts.findIndex(c => slug(c.id) === rest); if (n >= 0) { page = () => resultPage(n); title = A.contrasts[n].title; } }
  else if (kind === "enrichment" && A.enriched?.length) { page = () => enrichmentPage(rest); title = "Gene set enrichment"; }
  else if (kind === "compare" && rest && A.contrasts.length) page = () => intersections(rest);
  else if (kind === "list" || kind === "test") { page = () => listPage(kind === "list" ? rest : ""); title = "Multi-gene comparison"; }
  else if (kind === "heatmap") { page = () => heatPage(rest); title = "Sample heatmap"; }
  else if (!A.contrasts.length && h === "compare") page = async () => [el("h1", {}, "No comparison available"), el("p", {}, "This section has no comparison yet.")];
  else page = { home, datasets, compare: intersections, cells, quality: qualityPage, about, download: downloadPage }[h];
  title ||= { datasets: "Datasets", compare: "Intersections of gene lists", cells: "Single-cell RNA-seq", quality: "Quality control", about: "Methods", download: "Download" }[kind] || "";
  const part = { gene: "home", heatmap: "list", download: "datasets", dataset: "datasets", result: "datasets" }[kind] || h;
  document.querySelectorAll("nav a").forEach(a => a.hash === here(part) ? a.setAttribute("aria-current", "page") : a.removeAttribute("aria-current"));
  $("#by").hidden = !A.made_by || h === "home"; document.title = title ? `${title}, ${A.title}` : A.title;
  const late = setTimeout(() => main.replaceChildren(el("p.wait", {}, "Loading")), 250);
  let content; try { content = page ? await page() : [el("h1", {}, "Nothing here"), el("p", {}, "This gene or page is not in the atlas. Search another gene above.")]; }
  catch (e) { if (await renewed()) return; content = failure(e); }
  clearTimeout(late); if (turn !== turns) return;
  main.replaceChildren(...content.flat(9).filter(Boolean)); ($("#search-here") || $("header")).append(searching);
  if (view) $("h1", main)?.after(el("div.bar.share", { role: "group", "aria-label": "Share" }, copy("Copy link to this view", viewLink, "copy-link"), view.text && copy("Copy as text for an AI assistant", view.text, "copy-text")));
  if (borrowed().length) $("h1", main)?.after(el("p.flag.lent", {}, `Settings from the link you opened: ${borrowed().map(k => BORROWED[k](S[k])).join(", ")}. `, el("button", { type: "button", onclick: () => { for (const k of borrowed()) S[k] = mine[k]; mine = {}; lent = {}; history.replaceState(null, "", "#" + Evidence.unpack(decodeURIComponent(location.hash.slice(1)))[0]); route(); } }, "Use your own settings")));
  if (routed) main.focus({ preventScroll: true }); routed = true; was = location.hash;
  const to = target && $("#" + target); target = ""; to ? to.scrollIntoView({ block: "start" }) : scrollTo(0, back);
};
/* Light unless the reader asks for dark. */
const theme = $("#look"), dim = on => { on ? document.documentElement.setAttribute("data-look", "dark") : document.documentElement.removeAttribute("data-look"); theme.textContent = on ? "Light mode" : "Dark mode"; store.set("dark", on); };
theme.onclick = () => dim(!document.documentElement.hasAttribute("data-look")); dim(store.get("dark", false) === true);
const groupOf = c => c.group || "";
let species = [];
const enter = async key => { const was = section; section = key; let got; try { got = await Promise.all([get(base() + "index.json"), get(base() + "genes.json")]); } catch (e) { section = was; throw e; }
  [A, genes] = got; upper = genes.map(x => x.toUpperCase()); species = A.species; pair[0] = pair[1] = null; picks.length = 0; box.value = ""; box.placeholder = `Search a gene, for example ${cased("SOX2")}`;
  document.querySelectorAll("header a").forEach(a => { a.dataset.to ??= a.hash.slice(1); a.setAttribute("href", here(a.dataset.to)); });
  $("nav a[data-to=enrichment]").hidden = !A.enriched?.length;
  const menu = $("#species"); menu.hidden = species.length < 2; fill(menu, species.map(x => el("a", { to: cross(x.key, "home"), "aria-current": x.key === key ? "true" : null }, x.name)));
  const p = $("#private"); p.hidden = !A.private_build; p.textContent = `Private preview with unpublished results${A.private.length ? ` and data that are not public yet (${A.private.join(", ")})` : ""}. Please do not share.`; const by = $("#by"); by.textContent = A.made_by ? credit() + "." : ""; by.hidden = !A.made_by; $("#brand").textContent = A.title; };
enter("").then(() => {
  addEventListener("hashchange", route); return route(); })
  .catch(async e => { if (!(await renewed())) main.replaceChildren(...failure(e)); });
}
