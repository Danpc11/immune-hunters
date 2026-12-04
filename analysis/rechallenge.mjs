#!/usr/bin/env node
/**
 * Re-desafío: ¿la memoria inmunológica sirve, y el escape antigénico la anula?
 *
 * Fase de cebado: la población evoluciona contra un tumor antigénico, de modo que
 * se forman clones de memoria con esa especificidad.
 * Fase de re-desafío: se implanta una lesión nueva, o bien del mismo fenotipo
 * (emparejada) o bien sin antígeno (escape), conservando población y memoria.
 *
 * Si la memoria es real, la respuesta secundaria emparejada debe ser más rápida que
 * la primaria. Si además es específica, la ventaja debe desaparecer contra el escape.
 *
 *   node analysis/rechallenge.mjs --seeds 6 --prime 25 --challenge 6
 */
import fs from "node:fs";
import path from "node:path";
import {fileURLToPath} from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const {S, configure, initWorld, step} =
  await import(path.join(HERE, "..", "sim", "core.mjs"));

function parse(argv) {
  const o = {seeds: 6, prime: 25, challenge: 6, preset: "pdac", antigen: 0.7, agLoss: 0.005};
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i];
    if (a === "--seeds") o.seeds = +argv[++i];
    else if (a === "--prime") o.prime = +argv[++i];
    else if (a === "--challenge") o.challenge = +argv[++i];
    else if (a === "--preset") o.preset = argv[++i];
    else if (a === "--antigen") o.antigen = +argv[++i];
    else if (a === "--ag-loss") o.agLoss = +argv[++i];   // 0 = el antígeno no se pierde al cebar
    else throw new Error(`opción desconocida: ${a}`);
  }
  return o;
}

const runGen = () => {while (!step());};
const mean = a => a.reduce((s, x) => s + x, 0) / (a.length || 1);
const sd = a => {const m = mean(a); return Math.sqrt(mean(a.map(x => (x - m) ** 2)));};

/**
 * Una réplica: ceba, implanta la lesión de re-desafío y mide las primeras rondas.
 * @param {{seed:number, memory:0|1, escape:boolean}} cfg
 */
function replicate({seed, memory, memBonus = 1, escape, opt}) {
  // --- cebado contra tumor antigénico ---
  configure({preset: opt.preset, seed,
             params: {memory, memBonus, antigen: opt.antigen, agLoss: opt.agLoss}});
  S.genomes = null;
  initWorld();
  for (let g = 0; g < opt.prime; g++) runGen();
  const primed = S.hist.slice(-5);

  // --- lesión nueva: mismo fenotipo, o escape antigénico ---
  // El re-desafío mide SÓLO la primera ronda si challenge=1: la memoria se re-forma al
  // cerrar cada ronda, así que más allá de eso ya no se está midiendo la memoria cebada.
  configure({preset: opt.preset, seed: null, reset: false,
             params: {memory, memBonus,
                      antigen: escape ? 0.0 : opt.antigen, agLoss: opt.agLoss}});
  S.seed = null;                       // lesión nueva, no recidiva de clones residuales
  const gen0 = S.hist.length;
  initWorld();
  for (let g = 0; g < opt.challenge; g++) runGen();
  const chal = S.hist.slice(gen0);

  const perAgent = h => ({
    mem: h.mem_agents ? h.mem_kills / h.mem_agents : 0,
    // el denominador son los agentes de la ronda, no los 36 clones del repertorio
    naive: (h.n_agents - h.mem_agents) ? h.naive_kills / (h.n_agents - h.mem_agents) : 0,
  });
  return {
    seed, memory, memBonus, escape,
    primed_kills: mean(primed.map(h => h.kills)),
    primed_tumor: mean(primed.map(h => h.tumor)),
    chal_kills_first: chal[0].kills,
    chal_kills: mean(chal.map(h => h.kills)),
    chal_tumor: mean(chal.map(h => h.tumor)),
    chal_cleared: mean(chal.map(h => (h.cleared ? 1 : 0))),
    mem_agents: mean(chal.map(h => h.mem_agents)),
    mem_match: mean(chal.map(h => h.mem_match)),
    kills_per_mem: mean(chal.map(h => perAgent(h).mem)),
    kills_per_naive: mean(chal.map(h => perAgent(h).naive)),
  };
}

const opt = parse(process.argv.slice(2));
const ARMS = [
  {label: "sin reclutamiento",            memory: 0, memBonus: 0, escape: false},
  {label: "sólo persistencia clonal",     memory: 1, memBonus: 0, escape: false},
  {label: "memoria plena · emparejado",   memory: 1, memBonus: 1, escape: false},
  {label: "memoria plena · escape Ag",    memory: 1, memBonus: 1, escape: true},
];

console.log(`cebado ${opt.prime} gen (antígeno ${opt.antigen}) → re-desafío ${opt.challenge} gen`
  + ` · ${opt.seeds} semillas · preset ${opt.preset}\n`);
console.log("condición".padEnd(26) + "1ª ronda   lisis   tumor  control  match  lisis/mem  lisis/naíf");

const all = [];
for (const arm of ARMS) {
  const reps = [];
  for (let s = 1; s <= opt.seeds; s++) {
    reps.push(replicate({seed: 700 + s, memory: arm.memory, memBonus: arm.memBonus,
                         escape: arm.escape, opt}));
  }
  const col = k => mean(reps.map(r => r[k]));
  const row = {arm: arm.label, n: reps.length,
    first: col("chal_kills_first"), first_sd: sd(reps.map(r => r.chal_kills_first)),
    kills: col("chal_kills"), tumor: col("chal_tumor"), cleared: col("chal_cleared"),
    match: col("mem_match"), per_mem: col("kills_per_mem"), per_naive: col("kills_per_naive"),
    primed_kills: col("primed_kills")};
  all.push({...row, reps});
  console.log(arm.label.padEnd(26)
    + row.first.toFixed(0).padStart(7) + row.kills.toFixed(0).padStart(8)
    + row.tumor.toFixed(0).padStart(8) + (row.cleared * 100).toFixed(0).padStart(8) + "%"
    + row.match.toFixed(2).padStart(7)
    + row.per_mem.toFixed(1).padStart(10) + row.per_naive.toFixed(1).padStart(12));
}

console.log("\nDescomposición del efecto en la primera ronda del re-desafío:");
const base = all[0];
for (const r of all.slice(1)) {
  const d = 100 * (r.first - base.first) / (base.first || 1);
  console.log(`  ${r.arm.padEnd(28)} ${d >= 0 ? "+" : ""}${d.toFixed(0)}%  `
    + `(${base.first.toFixed(0)} ± ${base.first_sd.toFixed(0)} → `
    + `${r.first.toFixed(0)} ± ${r.first_sd.toFixed(0)} lisis)`);
}
const persist = all[1].first, full = all[2].first, esc = all[3].first;
console.log(`\n  atribuible a persistencia clonal : ${(100*(persist-base.first)/base.first).toFixed(0)}%`);
console.log(`  atribuible a la memoria en sí    : ${(100*(full-persist)/base.first).toFixed(0)}%`);
console.log(`  que sobrevive al escape antigénico: ${(100*(esc-persist)/base.first).toFixed(0)}%`);

fs.writeFileSync(path.join(HERE, "redesafio.json"), JSON.stringify(all, null, 1));
console.log("\n✓ analysis/redesafio.json");
