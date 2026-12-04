#!/usr/bin/env node
/**
 * Ablación sensorial del controlador evolucionado.
 *
 * Toma los genomas campeones, clona cada uno en toda la población y corre rondas de
 * prueba silenciando un canal sensorial a la vez: pone a cero los pesos que entran
 * desde esas entradas hacia la capa oculta, sin tocar nada más de la red.
 *
 * Convierte en experimento la pregunta "¿qué mecanismo hace que encuentren al tumor?":
 * si silenciar un canal no empeora la caza, ese canal no es el que las guía.
 *
 *   node analysis/ablation.mjs data/champ120.jsonl --seeds 8 --preset pdac
 */
import fs from "node:fs";
import path from "node:path";
import {fileURLToPath} from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const {S, configure, initWorld, step, NIN, NH, POP, TICK_S} =
  await import(path.join(HERE, "..", "sim", "core.mjs"));

/* Entradas de la red, en el orden en que stepAgent las llena. */
const INPUTS = [
  "grad quimiocina frente-atrás", "grad quimiocina izq-der", "nivel de quimiocina",
  "colágeno aquí", "colágeno adelante", "TGF-β", "oxígeno", "supresión Treg",
  "sen(ángulo al blanco)", "cos(ángulo al blanco)", "distancia al blanco",
  "reconocimiento del blanco", "energía", "agotamiento", "acoplado",
  "gen TCR propio", "sesgo",
];

/* Canales que se silencian juntos porque son un mismo sentido. */
const CHANNELS = {
  "ninguno (control)": [],
  "quimiotaxis direccional": [0, 1],
  "nivel de quimiocina": [2],
  "toda la quimiocina": [0, 1, 2],
  "blanco cercano (todo)": [8, 9, 10, 11],
  "sólo dónde está el blanco": [8, 9, 10],
  "sólo qué tan reconocible es": [11],
  "colágeno": [3, 4],
  "supresión (TGF-β, Treg)": [5, 7],
  "estado interno": [12, 13, 14],
};

function parse(argv) {
  const o = {champs: null, seeds: 8, preset: "pdac", genTicks: 2300};
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i];
    if (a === "--seeds") o.seeds = +argv[++i];
    else if (a === "--preset") o.preset = argv[++i];
    else if (a === "--gen-ticks") o.genTicks = +argv[++i];
    else if (!o.champs) o.champs = a;
    else throw new Error(`opción desconocida: ${a}`);
  }
  if (!o.champs) throw new Error("falta el archivo JSONL de campeones");
  return o;
}

/** Pone a cero los pesos que entran desde `inputs` hacia toda la capa oculta. */
function lesion(w, inputs) {
  const out = Float32Array.from(w);
  for (const i of inputs) for (let h = 0; h < NH; h++) out[h * NIN + i] = 0;
  return out;
}

/** Una ronda de prueba con la población entera clonada del campeón. */
function testRound({genome, inputs, seed, preset, genTicks}) {
  // La lesión borra pesos de la red, así que sólo tiene efecto con la política neuronal:
  // con la caminata por omisión (policy:0) la red no se consulta y la ablación no mediría nada.
  configure({preset, seed, genTicks, params: {policy: 1}});
  const gene = k => genome.genes[k] ?? 0.5;   // campeones antiguos sólo traen cuatro genes
  S.genomes = Array.from({length: POP}, () => ({
    w: lesion(genome.w, inputs),
    tcr: gene("tcr"), pd1: gene("pd1"), mmp: gene("mmp"), ifng: gene("ifng"),
    squeeze: gene("squeeze"), cxcr4: gene("cxcr4"), kchemo: gene("kchemo"), persist: gene("persist"),
    n: 1 / POP,
  }));
  initWorld();

  const firstContact = new Array(POP).fill(null);
  const agents = S.agents;
  let t = 0, closed = false;
  while (t < genTicks && !closed) {
    closed = step();                    // true cuando la ronda cierra
    t++;
    for (let i = 0; i < agents.length; i++) {
      if (firstContact[i] === null && agents[i].eng > 0) firstContact[i] = t;
    }
  }
  const h = S.hist[S.hist.length - 1];
  const reached = firstContact.filter(v => v !== null);
  return {
    kills: h.kills, tumor: h.tumor, healthy: h.hk,
    fracReached: reached.length / POP,
    contactMin: reached.length ? median(reached) * TICK_S / 60 : null,
  };
}

const median = a => {
  const s = [...a].sort((x, y) => x - y);
  return s.length % 2 ? s[(s.length - 1) / 2] : (s[s.length / 2 - 1] + s[s.length / 2]) / 2;
};
const mean = a => a.reduce((s, x) => s + x, 0) / a.length;

const opt = parse(process.argv.slice(2));
const champs = fs.readFileSync(opt.champs, "utf8").trim().split("\n").map(JSON.parse);
console.log(`${champs.length} campeón(es) × ${opt.seeds} arenas · preset ${opt.preset}`);
console.log(`genes del campeón 1: ` + Object.entries(champs[0].genes)
  .map(([k, v]) => `${k}=${v.toFixed(2)}`).join("  ") + "\n");
console.log("canal silenciado".padEnd(30) + "lisis   tumor  sano  llegan  1er contacto");

const rows = [];
for (const [name, inputs] of Object.entries(CHANNELS)) {
  const per = [];
  for (const genome of champs) {
    for (let s = 1; s <= opt.seeds; s++) {
      per.push(testRound({genome, inputs, seed: 1000 + s,
                          preset: opt.preset, genTicks: opt.genTicks}));
    }
  }
  const contacts = per.map(r => r.contactMin).filter(v => v !== null);
  const r = {
    canal: name, entradas: inputs.map(i => INPUTS[i]),
    lisis: mean(per.map(x => x.kills)), tumor: mean(per.map(x => x.tumor)),
    sano: mean(per.map(x => x.healthy)), llegan: mean(per.map(x => x.fracReached)),
    contacto_min: contacts.length ? median(contacts) : null,
    n: per.length,
  };
  rows.push(r);
  console.log(name.padEnd(30)
    + r.lisis.toFixed(1).padStart(6) + r.tumor.toFixed(0).padStart(8)
    + r.sano.toFixed(1).padStart(7) + (r.llegan * 100).toFixed(0).padStart(6) + "%"
    + (r.contacto_min === null ? "       n/a" : (r.contacto_min.toFixed(0) + " min").padStart(13)));
}

const c = rows[0];
console.log(`\nCambio en lisis respecto al control (${c.lisis.toFixed(1)} lisis/ronda):`);
for (const r of rows.slice(1)) {
  const d = 100 * (r.lisis - c.lisis) / (c.lisis || 1);
  console.log("  " + r.canal.padEnd(30) + (d >= 0 ? "+" : "") + d.toFixed(0) + "%");
}

fs.writeFileSync(path.join(HERE, "ablacion.json"), JSON.stringify(rows, null, 1));
console.log("\n✓ analysis/ablacion.json");
