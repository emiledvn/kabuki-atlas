"use strict";
/* What the atlas holds on one gene, as facts and as plain text. No page and no network in here: the portal and the
   connector for AI assistants (see portal/connector) both use this file, so that they always say the same. */
const Evidence = (() => {
  const slug = s => s.replace(/\./g, "--").replace(/[^A-Za-z0-9-]/g, "-");
  const fc = v => (Math.abs(v) < 0.005 ? "" : v > 0 ? "+" : "−") + Math.abs(v).toFixed(2);
  const pv = p => p === null || p === undefined ? "none" : p < 0.001 ? p.toExponential(0).replace("e-", "e−") : p.toFixed(p < 0.1 ? 3 : 2);
  const count = (n, one, many = one + "s") => `${n.toLocaleString("en")} ${n === 1 ? one : many}`;
  const mouse = A => A.organism === "Mus musculus";
  const cased = (A, g) => mouse(A) ? g[0] + g.slice(1).toLowerCase() : g;
  /* The gene lost in the mutant samples of a comparison. */
  const lost = c => { const g = (c.perturbed || "").toUpperCase(); return g === "KMT2D" || g === "KDM6A" ? g : g.includes("KDM6B") ? "KDM6B" : "UTY"; };
  /* UTY and KDM6B are knocked out in some studies of KDM6A. */
  const related = c => { const g = (c.perturbed || "").toUpperCase().match(/UTY|KDM6B/)?.[0]; return g ? `${g} is a gene related to KDM6A, not a known Kabuki syndrome gene.` : ""; };
  /* A comparison that can also be tested within families: patient against own parent. The default test stays the first one. */
  const byFamily = (c, strict) => { const f = c.family; if (!f) return ""; const k = without(c, strict) ? 1 : 0, [low, high] = f.exchanged[k];
    return `The test by family compares ${f.pairs[k]} patients with their own unaffected parent; patients without a parent in the study are left out. Pairs: ${f.source}. Every control is a parent, so differences between generations, such as age, cannot be separated from the mutation in either test; the study gives no ages. With ${f.pairs[k]} pairs, the FDR of the test by family is approximate: the full table in the download has ${f.genes[k]} genes at FDR < 0.05, and ${low} to ${high} are found when patient and parent are exchanged in some families.`; };
  /* `strict` everywhere: the results without the samples that quality control flagged. Only comparisons with such samples have them. */
  const without = (c, strict) => strict && c.both, tested = (c, strict) => without(c, strict) ? c.replicated_unflagged : c.replicated;
  const size = (c, strict) => without(c, strict) ? [c.cases_unflagged, c.controls_unflagged] : [c.cases, c.controls];
  const versus = (c, strict) => { const [a, b] = size(c, strict); return c.control_unit ? `${a} mutant ${c.unit} vs ${b} ${c.control_unit}` : `${a} mutant vs ${b} control ${c.unit}${lines(c, strict)}`; };
  const flags = c => c.flagged ? `${c.flagged} of ${count(c.libraries, "sample")} flagged` : "";
  /* Where the replicates are cultures, how many lines they come from. */
  const cultured = c => c.unit === "cultures";
  const lines = (c, strict) => { const [a, b] = without(c, strict) ? [c.case_lines_unflagged ?? c.case_lines, c.control_lines_unflagged ?? c.control_lines] : [c.case_lines, c.control_lines]; return !cultured(c) || !a ? "" : a === 1 && b === 1 ? ", one line per group" : `, from ${count(a, "mutant line")} and ${count(b, "control line")}`; };
  /* What ties the comparisons of one system together. */
  const kinship = A => mouse(A) ? "come from the same mice or the same study" : "share samples, a parental line or a tissue";
  const bySystem = list => { const m = new Map(); list.forEach(o => { const s = o.c.system || o.c.title; m.has(s) ? m.get(s).push(o) : m.set(s, [o]); }); return [...m]; };

  /* A link holds the state of its page: after four hyphens, parts of the form name-value with three hyphens between them.
     Letters, digits and hyphens only, because some hosts pass nothing else. A list repeats its name. */
  const pack = list => { const parts = list.filter(([, v]) => v !== null && v !== undefined && v !== "").map(([k, v]) => `${k}-${typeof v === "number" ? String(v).replace(".", "p") : v === true ? "yes" : v === false ? "no" : slug(String(v))}`); return parts.length ? "----" + parts.join("---") : ""; };
  const unpack = hash => { const at = hash.lastIndexOf("----"), m = new Map(); if (at < 0) return [hash, m];
    hash.slice(at + 4).split("---").forEach(p => { const k = p.indexOf("-"); if (k < 1) return; const name = p.slice(0, k); if (!m.has(name)) m.set(name, []); m.get(name).push(p.slice(k + 1)); }); return [hash.slice(0, at), m]; };
  const geneState = o => [["fdr", o.fdr], ["samples", o.strict ? "unflagged" : "all"], ["replicated", o.rep], ...(o.show.length ? o.show : ["none"]).map(g => ["show", g])];

  /* A comparison counts as tested only with replicates and an adjusted p-value. */
  const testable = x => (x.tested ?? x.c.replicated) && x.r[4] !== null;
  /* The gene is the one mutated in this comparison, so its change can be the mutation itself. */
  const own = (c, name) => (c.perturbed || "").toUpperCase().split(/[^A-Z0-9]+/).includes(name.toUpperCase()) || lost(c) === name.toUpperCase();
  const MARK = "†", marked = (c, name) => own(c, name) ? " " + MARK : "";
  /* Where the mutant samples come from, by the name of the system. */
  const ORIGINS = [["patient", /^patient/i, "Samples from patients"], ["edited", /^edited/i, "Edited cell lines"]];
  const origin = c => ORIGINS.find(([, rule]) => rule.test(c.system || ""))?.[0] || "";
  /* Genes on the Y chromosome, and XIST: they differ between the sexes whatever the mutation. */
  const SEXED = new Set("XIST TSIX RPS4Y1 RPS4Y2 DDX3Y UTY USP9Y EIF1AY EIF2S3Y KDM5D ZFY ZFY1 ZFY2 NLGN4Y TMSB4Y TXLNGY PRKY SRY TBL1Y PCDH11Y AMELY BCORP1 LINC00278 ANOS2P UBA1Y GM29650".split(" ")), sexed = name => SEXED.has(name.toUpperCase()) || /^TTTY\d/i.test(name);

  /* One row of a gene file is [comparison, log2FC x 1000, SE x 1000, p, FDR, mean count]. */
  const gene = (A, name, shard, o) => {
    const mine = new Map(shard.r.map(r => [r[0], r])); if (o.strict) shard.a.forEach(r => mine.set(r[0], r));
    const every = A.contrasts.map((c, n) => ({ c, n, r: mine.get(n), tested: tested(c, o.strict) })), wanted = every.filter(x => o.show.includes(lost(x.c)) && (!o.rep || x.tested));
    const shown = wanted.filter(x => x.r), absent = wanted.filter(x => !x.r), hit = x => testable(x) && x.r[4] < o.fdr;
    const able = shown.filter(testable), up = able.filter(x => hit(x) && x.r[1] > 0), down = able.filter(x => hit(x) && x.r[1] < 0), single = shown.filter(x => !x.tested);
    const tally = list => { const t = list.filter(testable), s = bySystem(t); return { tests: t.length, hits: t.filter(hit).length, able: s.length, found: s.filter(([, l]) => l.some(hit)).length }; };
    const systems = ["KMT2D", "KDM6A"].map(g => [g, bySystem(shown.filter(x => lost(x.c) === g))]).filter(([, s]) => s.length).map(([g, list]) => {
      const able = list.map(([s, l]) => [s, l.filter(testable)]).filter(([, l]) => l.length), way = able.map(([, l]) => l.every(x => x.r[1] > 0) ? "higher" : l.every(x => x.r[1] < 0) ? "lower" : "mixed"), all = able.flatMap(([, l]) => l.map(x => x.r[1] / 1000)), hits = able.flatMap(([, l]) => l.filter(hit));
      return { gene: g, list, higher: way.filter(w => w === "higher").length, lower: way.filter(w => w === "lower").length, mixed: way.filter(w => w === "mixed").length, low: Math.min(...all), high: Math.max(...all), reach: Math.max(...list.flatMap(([, l]) => l.map(x => Math.abs(x.r[1]) / 1000))),
        found: able.filter(([, l]) => l.some(hit)).length, able: able.length, opposite: new Set(hits.map(x => x.r[1] > 0)).size === 2 }; });
    return { name, o, shown, absent, tested: able, up, down, single, untested: shown.length - able.length - single.length, systems, total: tally(shown), hitSystems: bySystem([...up, ...down]).map(([s]) => s),
      origins: ORIGINS.map(([key, , words]) => ({ words, any: wanted.some(x => origin(x.c) === key), ...tally(shown.filter(x => origin(x.c) === key)) })).filter(x => x.any), mine: shown.filter(x => own(x.c, name)), others: tally(shown.filter(x => !own(x.c, name))), hidden: every.filter(({ c }) => !wanted.some(w => w.c === c)) };
  };
  /* The systems come first: comparisons of one system belong together, so their number alone says too much. */
  const sentence = f => { const { tested, up, down, single, untested, o, total } = f, calls = up.length + down.length, s = n => count(n, "testable system");
    if (!f.shown.length && !f.absent.length) return "No comparison of this section matches the selection.";
    return [!tested.length ? "This gene was not testable in any of the selected comparisons." : !calls ? `Not differentially expressed at FDR < ${o.fdr} in ${total.able === 1 ? "the one testable system" : `any of the ${s(total.able)}`} (${count(tested.length, "tested comparison")}).` :
      `Differentially expressed at FDR < ${o.fdr} in ${total.able === 1 ? "the one testable system" : `${total.found} of ${s(total.able)}`} (${calls} of ${count(tested.length, "tested comparison")}: ${[up.length && `${up.length} up`, down.length && `${down.length} down`].filter(Boolean).join(", ")}).`,
      single.length ? ` ${count(single.length, tested.length ? "more comparison" : "comparison")} not tested: no replicates.` : "",
      untested ? ` ${count(untested, "comparison")} without FDR: outliers or low counts.` : ""].join(""); };
  /* What a reader needs beside the counts, so that they are not taken for more than they are. */
  const share = t => t.tests ? `${t.found} of ${count(t.able, "testable system")} (${t.hits} of ${count(t.tests, "comparison")})` : "no testable comparison";
  const origins = f => f.tested.length && f.origins.length ? `${f.origins.map(x => `${x.words}: ${x.tests ? `${x.found} of ${count(x.able, "testable system")}` : "none testable"}`).join(". ")}.` : "";
  const cautions = (A, f) => { const { name, mine, others, tested, up, down } = f, calls = up.length + down.length;
    return [mine.length && `${name} is itself the mutated gene in ${mine.length === f.shown.length ? "all" : mine.length} of these comparisons, marked ${MARK}. Its change there can be the mutation itself and not a response to it.${mine.length < f.shown.length ? ` In the comparisons where another gene is mutated: ${others.tests ? `differentially expressed in ${share(others)}` : "none was testable"}.` : ""}`, mrna(A, name),
      calls > 1 && f.hitSystems.length === 1 && `${calls === 2 ? "Both" : `All ${calls}`} significant comparisons belong to one system (${f.hitSystems[0]}).`,
      tested.some(x => cultured(x.c)) && `In ${tested.every(x => cultured(x.c)) ? "all" : tested.filter(x => cultured(x.c)).length} of the ${count(tested.length, "tested comparison")}, the replicates are cultures, not separate donors or lines.`,
      mouse(A) && tested.length > 1 && "Cell type comparisons use the same mice as the whole-sample comparison and are not further evidence.",
      sexed(name) && `${name} differs between the sexes. Where mutant and control samples differ in sex, the fold change can reflect sex.`].filter(Boolean); };
  /* The same for the page, where the plots show the rest. */
  const brief = (A, f) => { const { name, mine, others, shown } = f; return [mine.length && `${MARK} ${name} is the mutated gene in ${mine.length === shown.length ? "all" : mine.length} of these comparisons, so its change there can be the mutation itself.${mine.length < shown.length ? ` Elsewhere: ${others.tests ? `differentially expressed in ${share(others)}` : "not testable"}.` : ""}`,
    mrna(A, name), sexed(name) && `${name} differs between the sexes: check the sex of the samples.`].filter(Boolean); };
  const agree = s => s.able ? `differentially expressed in ${s.found} of ${count(s.able, "testable system")}${s.opposite ? ", in opposite directions" : ""}.` : "no system was testable.";
  /* How far the systems agree, over those that could be tested. Nothing is averaged across them. */
  const consistency = s => { const n = s.able, rest = s.list.length - n, one = n > 1 && ["higher", "lower"].find(k => s[k] === n);
    return (n ? n === 1 ? `one system was testable, and the gene was ${s.found ? "" : "not "}differentially expressed there.` : `differentially expressed in ${s.found} of ${n} testable systems${s.opposite ? ", with opposite directions" : ""}. Direction of the fold change in ${n === 2 ? "both" : `these ${n}`}, regardless of significance: ${one ? `${one} in every comparison.` : `higher in ${s.higher}, lower in ${s.lower}, mixed in ${s.mixed}.`} Range of log2 fold changes: ${fc(s.low)} to ${fc(s.high)}.` : "no system was testable.")
      + (rest ? ` ${count(rest, n ? "more system" : "system")} could not be tested, so only the fold changes are given.` : ""); };
  const mrna = (A, name) => ["KMT2D", "KDM6A", "UTY", "KDM6B"].includes(name.toUpperCase()) ? `The mRNA level of ${name} does not show whether the protein is lost: a mutated allele can still be transcribed.` : "";

  /* Former or everyday names that people still type. MLL2 has been used for two genes, so both are offered. */
  const FORMER = { UTX: "KDM6A", MLL2: "KMT2D KMT2B", MLL4: "KMT2D KMT2B", ALR: "KMT2D", MLL3: "KMT2C", MLL: "KMT2A", MLL1: "KMT2A", JMJD3: "KDM6B", OCT4: "POU5F1", OCT3: "POU5F1", BRN2: "POU3F2", TBR2: "EOMES", CTIP2: "BCL11B", NGN1: "NEUROG1", NGN2: "NEUROG2", SLUG: "SNAI2", SNAIL: "SNAI1", KROX20: "EGR2", P75: "NGFR", TUJ1: "TUBB3", VGLUT1: "SLC17A7", VGLUT2: "SLC17A6", VGAT: "SLC32A1", P53: "TP53", P21: "CDKN1A", NCAM: "NCAM1", NCADHERIN: "CDH2", ECADHERIN: "CDH1", CMYC: "MYC", LIN28: "LIN28A", COUPTF1: "NR2F1", COUPTF2: "NR2F2" };
  const former = name => (FORMER[name.toUpperCase().replace(/[\s-]/g, "")] || "").split(" ").filter(Boolean);

  const about = A => `${A.title}${A.version ? `, version ${A.version}` : ""}, built ${A.built}. For research only, not a diagnostic result.${A.private_build ? " Private preview, not for sharing." : ""}`;
  /* Whether flagged samples count, for n comparisons that have some. */
  const sampled = (n, strict) => !n ? "No sample of these comparisons is flagged by quality control." : strict ? `Without the samples flagged by quality control. ${n === 1 ? "One comparison has" : `${n} comparisons have`} some.` : `${n === 1 ? "One comparison includes" : `${n} comparisons include`} samples flagged by quality control, given in the last column. Results without them are available too.`;
  const table = (head, rows) => [head, ...rows].map(r => r.join(" | ")).join("\n");
  const result = (x, o) => !x.tested ? "not replicated, not tested" : x.r[4] === null ? "no adjusted p-value" : x.r[4] < o.fdr ? x.r[1] > 0 ? "upregulated" : "downregulated" : "not significant";
  const interval = r => r[2] === null ? "none" : `${fc((r[1] - 1.96 * r[2]) / 1000)} to ${fc((r[1] + 1.96 * r[2]) / 1000)}`;
  const sourceOf = (A, ids) => [...new Set(ids)].map(id => A.datasets.find(d => d.id === id)).map(d => `- ${d.source}: ${d.study && d.study !== d.source ? d.study : d.title}${d.record && d.access !== "private" ? `. Data: ${d.record}` : ""}${d.url && d.paper_licence !== "no paper" ? `. Paper: ${d.url}` : ""}`).filter((x, i, a) => a.indexOf(x) === i);
  /* Notes on the design of the datasets. */
  const remarks = (A, ids) => { const out = [...new Set(ids)].map(id => A.datasets.find(d => d.id === id)).map(d => [d.source, d.limits || []]).filter(([, l]) => l.length).map(([s, l]) => `- ${s}: ${l.join(" ")}`); return out.length ? ["", "NOTES ON THE DATASETS", ...out] : []; };
  /* The gene page as plain text, for a notebook or an AI assistant. */
  const text = (A, f, link, more = []) => { const { o, name } = f, rows = f.shown.map(x => [x.c.title + marked(x.c, name), cased(A, x.c.perturbed || "").replace(/_/g, " "), x.c.system, versus(x.c, o.strict), fc(x.r[1] / 1000), interval(x.r), !x.tested ? "not tested" : pv(x.r[4]), result(x, o), data(A, x).source, [!o.strict && flags(x.c), x.c.warning].filter(Boolean).join("; ")]);
    return [`${name}, ${mouse(A) ? "mouse" : "human"}: differential expression, mutant vs control`, about(A), !!link && `This view: ${link}`, "",
      "SUMMARY", "- " + sentence(f), origins(f) ? "- " + origins(f) : null, ...cautions(A, f).map(m => "- " + m), ...f.systems.map(s => `- ${cased(A, s.gene)} mutated: ${consistency(s)}`),
      f.absent.length ? `- Below the expression filter, so no result, in ${count(f.absent.length, "comparison")}: ${f.absent.map(x => x.c.title).join("; ")}.` : f.shown.length ? "- Measured in every selected comparison." : null,
      f.hidden.length ? `- Not selected in this view, and not counted: ${f.hidden.map(x => x.c.title).join("; ")}.` : null,
      "- " + sampled(f.shown.filter(x => x.c.flagged).length, o.strict), ...more.map(m => "- " + m), "",
      "COMPARISONS", rows.length ? table(["comparison", "mutated gene", "system", "groups", "log2 fold change", "95% CI", "FDR", `result at FDR < ${o.fdr}`, "source", "QC note"], rows) : "No result for this gene in the selected comparisons.", "",
      "HOW TO READ THIS", `- Log2 fold change: mutant vs control. +1 is twofold higher in the mutant, −1 twofold lower.`,
      `- Comparisons of one system ${kinship(A)}. Count systems, not comparisons.`,
      "- There is no estimate across studies: they differ in cell type, protocol and sample size. Please do not average the fold changes.",
      "- Not significant means that these samples did not show a difference, not that there is none. Small groups detect only large changes.",
      "- Comparisons without replicates give a fold change only. They are neither support nor contradiction.",
      f.tested.some(x => cultured(x.c)) && "- Where the replicates are cultures of one line per group, a test shows a difference between the two lines. It does not separate the mutation from other differences between them.",
      mouse(A) && "- FDR: for cell types, p-values are adjusted over all cell types tested in the same age group, so an interval that excludes 0 can come with a high FDR.", f.mine.length && `- ${MARK} The gene of this page is the one mutated in this comparison.`,
      `- ${mouse(A) ? "Mouse" : "Human"} data only. ${mouse(A) ? "Human" : "Mouse"} results are kept apart.`, ...remarks(A, f.shown.map(x => x.c.dataset)), "", "SOURCES", ...sourceOf(A, f.shown.map(x => x.c.dataset))].filter(l => typeof l === "string").join("\n"); };
  const data = (A, x) => A.datasets.find(d => d.id === x.c.dataset);
  return { slug, fc, pv, count, cased, lost, related, byFamily, size, versus, tested, flags, kinship, cultured, bySystem, pack, unpack, geneState, gene, sentence, origins, cautions, brief, agree, consistency, testable, own, marked, MARK, sexed, remarks, mrna, former, about, table, result, interval, sourceOf, text };
})();
if (typeof module === "object") module.exports = Evidence;
