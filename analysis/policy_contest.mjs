#!/usr/bin/env node
/**
 * ¿Aporta algo la red neuronal evolucionada frente a una caminata bien parametrizada?
 *
 * Es la pregunta que decide si el método vale la pena, y sin ella la contribución del
 * controlador no es evaluable. Tres brazos con el mismo microambiente, la misma genética
 * accesoria y el mismo presupuesto evolutivo:
 *
 *   caminata     política fija: quimiotaxis persistente, con ganancia y persistencia
 *                evolucionadas (no es un hombre de paja mal parametrizado)
 *   red sin mem. la red completa, con el contexto recurrente forzado a cero
 *   red completa la red recurrente con memoria de trabajo
 *
 * La diferencia entre el primero y el segundo mide qué aporta usar más información con una
 * política no lineal. La diferencia entre el segundo y el tercero mide qué aporta la memoria.
 *
 *   node analysis/policy_contest.mjs --seeds 6 --generations 22 --preset pdac
 */
import fs from "node:fs";
import path from "node:path";
import {fileURLToPath} from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const {runReplicate} = await import(path.join(HERE, "..", "sim", "core.mjs"));

function parse(argv) {
  const o = {seeds: 6, generations: 22, preset: "pdac", last: 6};
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i];
    if (a === "--seeds") o.seeds = +argv[++i];
    else if (a === "--generations") o.generations = +argv[++i];
    else if (a === "--preset") o.preset = argv[++i];
    else if (a === "--last") o.last = +argv[++i];
    else throw new Error("opción desconocida: " + a);
  }
  return o;
}

const ARMS = [
  {label: "caminata persistente", params: {policy: 0}},
  {label: "red sin memoria",      params: {policy: 1, recur: 0}},
  {label: "red completa",         params: {policy: 1, recur: 1}},
];
const METRICS = ["kills_per_ctl_day", "tumor", "dist_median", "frac_in_nest",
                 "frac_contacted", "disseminated", "mmp", "squeeze", "cxcr4", "kchemo", "persist"];

const mean = a => a.reduce((s, x) => s + x, 0) / (a.length || 1);
const sd = a => {const m = mean(a); return Math.sqrt(mean(a.map(x => (x - m) ** 2)));};

const opt = parse(process.argv.slice(2));
console.log(`${opt.preset} · ${opt.seeds} semillas × ${opt.generations} generaciones`
  + ` · se promedian las últimas ${opt.last}\n`);

const results = {};
for (const arm of ARMS) {
  const per = [];
  for (let s = 1; s <= opt.seeds; s++) {
    const {hist} = runReplicate({preset: opt.preset, params: arm.params,
                                 seed: 500 + s, generations: opt.generations});
    const tail = hist.slice(-opt.last);
    const row = {seed: 500 + s};
    for (const k of METRICS) {
      const vals = tail.map(h => h[k]).filter(v => v !== null && v !== undefined);
      row[k] = vals.length ? mean(vals) : NaN;
    }
    per.push(row);
  }
  results[arm.label] = per;
}

const hdr = ["política", "lisis/CTL/d", "tumor", "dist µm", "en nido", "contacto", "disem"];
console.log(hdr[0].padEnd(22) + hdr.slice(1).map(h => h.padStart(12)).join(""));
for (const [label, per] of Object.entries(results)) {
  const g = k => mean(per.map(r => r[k]));
  console.log(label.padEnd(22)
    + g("kills_per_ctl_day").toFixed(2).padStart(12)
    + g("tumor").toFixed(0).padStart(12)
    + g("dist_median").toFixed(0).padStart(12)
    + (100 * g("frac_in_nest")).toFixed(0).padStart(11) + "%"
    + (100 * g("frac_contacted")).toFixed(0).padStart(11) + "%"
    + g("disseminated").toFixed(0).padStart(12)
    + ("  mmp " + g("mmp").toFixed(2) + " sq " + g("squeeze").toFixed(2)
       + " cxcr4 " + g("cxcr4").toFixed(2) + " kq " + g("kchemo").toFixed(2)
       + " per " + g("persist").toFixed(2)));
}

/** Wilcoxon pareado por semilla, exacto para n pequeña. */
function wilcoxon(x, y) {
  const d = x.map((v, i) => y[i] - v).filter(v => v !== 0);
  const n = d.length;
  if (!n) return {p: 1, n: 0, delta: 0};
  const r = d.map((v, i) => ({a: Math.abs(v), s: Math.sign(v), i}))
             .sort((p, q) => p.a - q.a)
             .map((o, idx) => ({...o, rank: idx + 1}));
  let wPlus = 0;
  for (const o of r) if (o.s > 0) wPlus += o.rank;
  // distribución exacta por enumeración de signos
  let count = 0, total = 1 << n;
  for (let m = 0; m < total; m++) {
    let w = 0;
    for (let b = 0; b < n; b++) if (m & (1 << b)) w += r[b].rank;
    if (w <= Math.min(wPlus, n * (n + 1) / 2 - wPlus)) count++;
  }
  return {p: Math.min(1, 2 * count / total), n, delta: mean(d)};
}

console.log("\nContrastes pareados por semilla (Wilcoxon exacto):");
const pairs = [
  ["caminata persistente", "red sin memoria", "qué aporta la política no lineal"],
  ["red sin memoria", "red completa", "qué aporta la memoria de trabajo"],
  ["caminata persistente", "red completa", "efecto total del controlador"],
];
for (const [A, B, why] of pairs) {
  console.log(`\n  ${A} → ${B}   (${why})`);
  for (const k of ["kills_per_ctl_day", "tumor", "dist_median"]) {
    const x = results[A].map(r => r[k]), y = results[B].map(r => r[k]);
    const {p, delta} = wilcoxon(x, y);
    console.log(`    ${k.padEnd(20)} Δ=${delta >= 0 ? "+" : ""}${delta.toFixed(2).padStart(8)}`
      + `   p=${p.toFixed(3)}`);
  }
}

fs.writeFileSync(path.join(HERE, "contienda_politicas.json"),
  JSON.stringify({opt, results}, null, 1));
console.log("\n✓ analysis/contienda_politicas.json");
