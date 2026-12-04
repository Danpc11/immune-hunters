#!/usr/bin/env node
/**
 * Batería de validación del modelo contra datos y resultados externos.
 *
 * Reproducir los fracasos conocidos es lo que distingue a un modelo de un juguete, así que
 * esta batería es la que hay que correr después de cualquier cambio al núcleo.
 *
 *   node analysis/validate.mjs cinetica    tasa de lisis contra el rango medido de Halle 2016
 *   node analysis/validate.mjs estroma     depleción estromal: Rhim/Özdemir 2014 y HALO-301
 *   node analysis/validate.mjs memoria     respuesta secundaria y especificidad antigénica
 *   node analysis/validate.mjs todo
 *
 * Opciones:  --seeds n   --generations n   --last n
 */
import path from "node:path";
import {fileURLToPath} from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const {runReplicate, S, configure, initWorld, step} =
  await import(path.join(HERE, "..", "sim", "core.mjs"));

const mean = a => a.reduce((s, x) => s + x, 0) / (a.length || 1);
const argv = process.argv.slice(2);
const part = argv[0] || "todo";
const num = (flag, d) => {const i = argv.indexOf(flag); return i >= 0 ? +argv[i + 1] : d;};
const SEEDS = num("--seeds", 3), GENS = num("--generations", 20), LAST = num("--last", 6);

/** Promedia las últimas generaciones de una réplica. */
function tail(hist, keys) {
  const t = hist.slice(-LAST);
  const o = {};
  for (const k of keys) {
    const v = t.map(h => h[k]).filter(x => x !== null && x !== undefined);
    o[k] = v.length ? mean(v) : NaN;
  }
  o.disseminated = hist[hist.length - 1].disseminated;
  return o;
}
const KEYS = ["kills_per_ctl_day", "tumor", "dist_median", "frac_in_nest",
              "tcr", "pd1", "mmp", "ifng", "squeeze", "cxcr4", "kchemo", "persist", "noag", "loss"];

function arm(preset, params, seeds = SEEDS, gens = GENS) {
  const rows = [];
  for (let s = 1; s <= seeds; s++) {
    rows.push(tail(runReplicate({preset, params, seed: 600 + s, generations: gens}).hist, KEYS));
  }
  const o = {};
  for (const k of [...KEYS, "disseminated"]) o[k] = mean(rows.map(r => r[k]));
  return o;
}

if (part === "cinetica" || part === "todo") {
  console.log("\n=== Cinética: lisis por linfocito por día ===");
  console.log("Referencia in vivo: Halle et al., Immunity 2016 → 2–16, mediana ≈4.5");
  console.log("(infección viral en piel y bazo: tejido laxo, no estroma desmoplásico)\n");
  console.log("preset".padEnd(10) + "lisis/d".padStart(9) + "¿en rango?".padStart(12)
    + "tumor".padStart(8) + "dist µm".padStart(9) + "en nido".padStart(9));
  for (const p of ["mel", "tnbc", "pdac"]) {
    const r = arm(p, {});
    const inRange = r.kills_per_ctl_day >= 2 && r.kills_per_ctl_day <= 16;
    console.log(p.padEnd(10) + r.kills_per_ctl_day.toFixed(2).padStart(9)
      + (inRange ? "sí" : "no").padStart(12)
      + r.tumor.toFixed(0).padStart(8)
      + (isNaN(r.dist_median) ? "—" : r.dist_median.toFixed(0)).padStart(9)
      + (100 * r.frac_in_nest).toFixed(0).padStart(8) + "%");
  }
}

if (part === "estroma" || part === "todo") {
  console.log("\n=== Depleción estromal ===");
  console.log("Referencia: Rhim y Özdemir, Cancer Cell 2014 (depletar acelera el tumor)");
  console.log("y HALO-301, JCO 2020 (PEGPH20 no mejoró supervivencia)\n");
  console.log("condición".padEnd(28) + "lisis/d".padStart(9) + "tumor".padStart(8)
    + "disem".padStart(8) + "MMP".padStart(7));
  // evolve:0 en TODOS los brazos, el de control incluido. Antes esta comparación corría con el
  // repertorio libre, en contra de la regla del propio proyecto: un paciente no evoluciona su
  // repertorio durante la terapia, así que dejarlo evolucionar sobreestima la adaptación y
  // puede invertir el signo de la intervención. El veredicto con semillas pareadas está en
  // analysis/signos.mjs; esta tabla es descriptiva.
  console.log("(repertorio congelado en los cuatro brazos; el veredicto está en signos.mjs)\n");
  const conds = [
    ["estroma intacto", {}],
    ["depleción −50%", {stroma: .45, xlink: .40, caf: .42}],
    ["depleción −85%", {stroma: .14, xlink: .12, caf: .13}],
    ["fibras radiales TACS-3", {tacs: .85}],
  ];
  for (const [lbl, pr] of conds) {
    const r = arm("pdac", {...pr, evolve: 0});
    console.log(lbl.padEnd(28) + r.kills_per_ctl_day.toFixed(2).padStart(9)
      + r.tumor.toFixed(0).padStart(8) + r.disseminated.toFixed(0).padStart(8)
      + r.mmp.toFixed(2).padStart(7));
  }
}

if (part === "memoria" || part === "todo") {
  console.log("\n=== Memoria inmunológica ===");
  console.log("Se compara con y sin compartimento, y se descompone el efecto\n");
  console.log("condición".padEnd(28) + "lisis/d".padStart(9) + "tumor".padStart(8)
    + "control".padStart(9));
  for (const [lbl, pr] of [["sin memoria", {memory: 0}],
                           ["sólo persistencia clonal", {memory: 1, memBonus: 0}],
                           ["memoria plena", {memory: 1, memBonus: 1}]]) {
    const rows = [];
    for (let s = 1; s <= SEEDS; s++) {
      const h = runReplicate({preset: "pdac", params: pr, seed: 600 + s, generations: GENS}).hist;
      const t = h.slice(-LAST);
      rows.push({k: mean(t.map(x => x.kills_per_ctl_day)), t: mean(t.map(x => x.tumor)),
                 c: mean(t.map(x => (x.cleared ? 1 : 0)))});
    }
    console.log(lbl.padEnd(28) + mean(rows.map(r => r.k)).toFixed(2).padStart(9)
      + mean(rows.map(r => r.t)).toFixed(0).padStart(8)
      + (100 * mean(rows.map(r => r.c))).toFixed(0).padStart(8) + "%");
  }
}

if (part === "rasgos" || part === "todo") {
  console.log("\n=== Rasgos que evolucionan, por microambiente ===\n");
  console.log("preset".padEnd(8) + ["TCR↔NKR", "PD-1", "MMP", "IFN-γ", "deform", "CXCR4",
    "quimio", "persist"].map(h => h.padStart(9)).join(""));
  for (const p of ["mel", "tnbc", "pdac"]) {
    const r = arm(p, {});
    console.log(p.padEnd(8) + ["tcr", "pd1", "mmp", "ifng", "squeeze", "cxcr4", "kchemo", "persist"]
      .map(k => r[k].toFixed(2).padStart(9)).join(""));
  }
}
console.log();
