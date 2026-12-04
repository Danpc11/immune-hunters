#!/usr/bin/env node
/**
 * Banco de ensayos virtuales: reproducir desenlaces ya conocidos antes de proponer uno nuevo.
 *
 *   node analysis/ensayos.mjs --seeds 8 --generations 20 --last 6 --jobs 25 --out ensayos.csv
 *   node analysis/ensayos.mjs --ensayo halo301 --seeds 12
 *   node analysis/ensayos.mjs --base exChronic=0.006 --seeds 8   (sobrescribe el microambiente BASE)
 *
 * Es distinto de analysis/signos.mjs, y la diferencia importa. Allí se comprueba el signo de un
 * MECANISMO sobre la distribución espacial; aquí se comprueba el desenlace de una TERAPIA sobre
 * la carga tumoral, que es lo que tendría que acertar un modelo al que se le vaya a pedir que
 * recomiende tratamiento. Un modelo puede tener la mecánica bien y seguir ordenando mal las
 * terapias, que es precisamente el error que haría inútil todo lo demás.
 *
 * La salida es un marcador: cuántos de los desenlaces conocidos reproduce. Ese número es la
 * licencia del modelo para opinar sobre una combinación que nadie ha probado. Sin él, una
 * recomendación novedosa es una opinión con decimales.
 *
 * Tres de los cinco ensayos esperan que la terapia NO funcione. No es pesimismo: son los casos
 * que de verdad discriminan, porque cualquier modelo donde la inmunidad mejora al quitarle
 * obstáculos los falla, y son los que la clínica ya zanjó.
 *
 * Como en signos.mjs: repertorio congelado en todos los brazos (un paciente no evoluciona su
 * repertorio durante la terapia), semillas pareadas, y el veredicto exige consistencia entre
 * semillas y no una diferencia de medias.
 */
import {fork} from "node:child_process";
import {availableParallelism} from "node:os";
import fs from "node:fs";
import path from "node:path";
import {fileURLToPath} from "node:url";
import {modelHash} from "../sim/provenance.mjs";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const argv = process.argv.slice(2);
const num = (f, d) => {const i = argv.indexOf(f); return i >= 0 ? +argv[i + 1] : d;};
const str = (f, d) => {const i = argv.indexOf(f); return i >= 0 ? argv[i + 1] : d;};
const media = a => {const v = a.filter(Number.isFinite);
                    return v.length ? v.reduce((s, x) => s + x, 0) / v.length : NaN;};

/* El microambiente sobre el que se trata. Es el punto al que llegó la calibración del escalón 1:
 * vasos en el estroma, agotamiento acoplado al tránsito, egreso y vida del efector plausible.
 * Tratar sobre un microambiente que no reproduce el fenotipo humano no significaría nada. */
const BASE = {
  continuo: 1, evolve: 0,
  // exChronic calibrado contra el fracaso del anti-PD-1 en monoterapia (barrido 0.002–0.010,
  // 8 semillas): con 0.002 el anti-PD-1 solo baja el tumor un 5% y las dos combinaciones con
  // PD-1 salen contradichas; 0.006 es el menor valor sin contradicciones. Ver README.
  vesselClearUm: 200, exChronic: 0.006, egress: 0.00012, lifeH: 48,
  recruit: 0.008, recruitFloor: 0.10, chemoBasal: 0.06, dwellMin: 15,
};

/* `endpoint` es la carga tumoral: menos es mejor. `esperado` es el signo de (brazo − contra)
 * que la clínica obliga a reproducir: −1 mejora, +1 empeora, 0 sin cambio apreciable. */
const ENSAYOS = {
  halo301: {
    titulo: "Degradar la matriz no mejora el desenlace",
    fuente: "HALO-301 (NCT02715804), Van Cutsem et al., J Clin Oncol 2020;38(27):3185, "
      + "doi 10.1200/JCO.20.00590. PEGPH20 + nab-paclitaxel/gemcitabina frente a placebo + AG "
      + "en PDAC metastásico con hialurónico alto, 492 pacientes tratados: supervivencia global "
      + "11.2 frente a 11.5 meses (HR 1.00, IC95% 0.80–1.27). Humano, fase III.",
    brazos: {control: {}, pegph20: {stroma: 0.45}},
    comparaciones: [{brazo: "pegph20", contra: "control", esperado: 0}],
  },
  checkpoint: {
    titulo: "El punto de control en monoterapia no funciona en PDAC",
    fuente: "El PDAC con reparación de desajustes intacta (la gran mayoría) es refractario a "
      + "anti-PD-1/PD-L1 en monoterapia; es el resultado que motiva toda la literatura de "
      + "combinaciones que siguen. Humano.",
    brazos: {control: {}, antipd1: {pd1block: 1}},
    comparaciones: [{brazo: "antipd1", contra: "control", esperado: 0}],
  },
  estroma: {
    titulo: "Depletar el estroma acelera el tumor",
    fuente: "Rhim et al., Cancer Cell 2014;25:735 (PMID 24856585); Özdemir et al., Cancer Cell "
      + "2014;25:719 (PMID 24856586); Chen et al., Cancer Cell 2021;39:548 (PMID 33667385). "
      + "Quitar Shh, miofibroblastos αSMA+ o colágeno I acelera la progresión y, en Chen, "
      + "además reduce la infiltración de CD8. Ratón.",
    brazos: {control: {}, depleto: {stroma: 0.14, xlink: 0.12, caf: 0.13}},
    comparaciones: [{brazo: "depleto", contra: "control", esperado: +1}],
  },
  cxcr4: {
    titulo: "Bloquear CXCR4 sinergiza con el punto de control",
    fuente: "Feig et al., PNAS 2013;110(50):20212, doi 10.1073/pnas.1320318110. AMD3100 induce "
      + "acumulación rápida de T entre las células tumorales y sinergiza con anti-PD-L1; "
      + "ninguno de los dos solo basta. Ratón.",
    brazos: {control: {}, amd: {cxcr4block: 1}, antipd1: {pd1block: 1},
             combo: {cxcr4block: 1, pd1block: 1}},
    // sinergia: la combinación tiene que batir a CADA monoterapia, no sólo al control
    comparaciones: [{brazo: "combo", contra: "amd", esperado: -1},
                    {brazo: "combo", contra: "antipd1", esperado: -1}],
  },
  csf1r: {
    titulo: "Depletar macrófagos mejora el punto de control, sin erradicar",
    fuente: "Peranzoni et al., PNAS 2018;115(17):E4041, doi 10.1073/pnas.1720948115. Bloquear "
      + "CSF1R restaura la migración de CD8 y la entrada a los nidos y mejora el anti-PD-1, "
      + "pero NO erradica el tumor. Humano y ratón.",
    brazos: {control: {}, antipd1: {pd1block: 1}, combo: {macro: 0, pd1block: 1}},
    comparaciones: [{brazo: "combo", contra: "antipd1", esperado: -1}],
  },
};

/* ---------- proceso hijo ---------- */
if (process.env.IH_ENS_WORKER === "1") {
  const {runReplicate} = await import(path.join(HERE, "..", "sim", "core.mjs"));
  process.on("message", job => {
    if (job === "stop") return process.exit(0);
    try {
      const {params, base, seed, gens, last} = job;
      const {hist} = runReplicate({preset: "pdac", params: {...base, ...params},
                                   seed, generations: gens});
      const t = hist.slice(-last);
      process.send({...job, out: {
        tumor: media(t.map(h => h.tumor)),
        fun_frac_tumor: media(t.map(h => h.fun_frac_tumor)),
        fun_tumor_mm2: media(t.map(h => h.fun_tumor_mm2)),
        til_tumor_mm2: media(t.map(h => h.til_tumor_mm2)),
        kills_per_ctl_day: media(t.map(h => h.kills_per_ctl_day)),
        disseminated: hist[hist.length - 1].disseminated,
      }});
    } catch (e) { process.send({...job, error: String(e && e.message || e)}); }
  });
}

/* ---------- proceso padre ---------- */
else {
  const SEEDS = num("--seeds", 8), GENS = num("--generations", 18), LAST = num("--last", 5);
  const JOBS = Math.max(1, Math.min(num("--jobs", availableParallelism() - 1), 128));
  const ENDPOINT = str("--endpoint", "tumor");
  const solo = str("--ensayo", null);
  // --base k=v,... sobrescribe el microambiente de partida en todos los brazos, para calibrar
  // un parámetro de BASE contra el marcador sin editar el archivo.
  const base = {...BASE};
  for (const kv of (str("--base", "") || "").split(",").filter(Boolean)) {
    const [k, v] = kv.split("=");
    if (!(k in BASE) && !process.argv.includes("--forzar")) {
      console.error(`--base: ${k} no está en BASE (${Object.keys(BASE).join(", ")}); --forzar para aceptarlo`);
      process.exit(2);
    }
    base[k] = +v;
  }
  const nombres = solo ? [solo] : Object.keys(ENSAYOS);
  for (const n of nombres) if (!ENSAYOS[n]) {
    console.error(`Ensayo desconocido: ${n}. Hay: ${Object.keys(ENSAYOS).join(", ")}`);
    process.exit(2);
  }

  // Deduplicado por parámetros y semilla: el brazo de control y las monoterapias se repiten
  // entre ensayos, y repetirlas sería gastar el doble sin aprender nada.
  const unicos = new Map();
  for (const n of nombres) for (const [brazo, params] of Object.entries(ENSAYOS[n].brazos)) {
    for (let s = 0; s < SEEDS; s++) {
      const seed = 7200 + s, clave = `${JSON.stringify(params)}|${seed}`;
      if (!unicos.has(clave)) unicos.set(clave, {params, base, seed, gens: GENS, last: LAST, destinos: []});
      unicos.get(clave).destinos.push({ensayo: n, brazo});
    }
  }
  const pend = [...unicos.values()], total = pend.length;
  const pedidas = nombres.reduce((s, n) => s + Object.keys(ENSAYOS[n].brazos).length, 0) * SEEDS;
  const res = {};
  for (const n of nombres) {res[n] = {}; for (const b of Object.keys(ENSAYOS[n].brazos)) res[n][b] = [];}

  process.stderr.write(`${nombres.length} ensayo(s) · ${total} réplicas distintas`
    + ` (de ${pedidas} pedidas) · ${GENS} rondas · repertorio congelado · ${JOBS} procesos\n`);
  let done = 0, fallidos = 0;
  const t0 = Date.now(), enCurso = new Map();

  await new Promise(resolve => {
    let live = 0;
    const siguiente = w => {const t = pend.shift(); if (t) {enCurso.set(w, t); w.send(t);} else w.send("stop");};
    const lanzar = () => {
      const w = fork(fileURLToPath(import.meta.url), [], {env: {...process.env, IH_ENS_WORKER: "1"}});
      live++;
      w.on("message", msg => {
        enCurso.delete(w);
        if (msg.error) fallidos++;
        else for (const d of msg.destinos) res[d.ensayo][d.brazo].push({seed: msg.seed, ...msg.out});
        done++;
        const el = (Date.now() - t0) / 1000;
        process.stderr.write(`\r  ${done}/${total} · ${el.toFixed(0)} s · ETA `
          + `${((el / done) * (total - done)).toFixed(0)} s` + (fallidos ? ` · ${fallidos} fallidas` : "") + "   ");
        siguiente(w);
      });
      w.on("exit", code => {
        live--;
        const p = enCurso.get(w);
        if (p) {enCurso.delete(w); pend.unshift(p);
          process.stderr.write(`\n  worker caído (${code}); se reencola\n`);}
        if (pend.length) lanzar(); else if (live === 0) resolve();
      });
      siguiente(w);
    };
    for (let i = 0; i < Math.min(JOBS, pend.length); i++) lanzar();
  });
  process.stderr.write("\n");

  console.log(`\nBanco de ensayos virtuales · núcleo ${modelHash()} · desenlace: ${ENDPOINT}`
    + ` (menos es mejor) · ${SEEDS} semillas pareadas, ${GENS} rondas`);
  console.log(`base: ${Object.entries(base).map(([k, v]) => `${k}=${v}`).join(" ")}\n`);

  let aciertos = 0, pruebas = 0, encontra = 0;
  for (const n of nombres) {
    const E = ENSAYOS[n];
    console.log("─".repeat(78));
    console.log(E.titulo);
    console.log("  " + E.fuente.replace(/(.{1,74})(\s|$)/g, "$1\n  ").trim() + "\n");
    for (const b of Object.keys(E.brazos)) {
      const v = res[n][b].map(r => r[ENDPOINT]);
      console.log(`  ${b.padEnd(10)} ${ENDPOINT} ${media(v).toFixed(1).padStart(7)}`
        + `   efectores funcionales en nido ${media(res[n][b].map(r => r.fun_frac_tumor)).toFixed(2)}`);
    }
    for (const c of E.comparaciones) {
      pruebas++;
      const A = res[n][c.brazo], B = res[n][c.contra];
      const pares = B.map(b => {const a = A.find(x => x.seed === b.seed);
        return a ? Math.sign(a[ENDPOINT] - b[ENDPOINT]) : 0;}).filter(s => s !== 0);
      const mA = media(A.map(r => r[ENDPOINT])), mB = media(B.map(r => r[ENDPOINT]));
      const rel = mB !== 0 ? (mA - mB) / Math.abs(mB) : NaN;
      let veredicto;
      if (!pares.length) veredicto = "sin datos";
      else if (c.esperado === 0) {
        veredicto = Math.abs(rel) < 0.10 ? "reproduce"
          : (pares.filter(s => s === Math.sign(rel)).length >= 0.75 * pares.length
             ? "NO REPRODUCE" : "no concluyente");
      } else {
        const ok = pares.filter(s => s === c.esperado).length;
        veredicto = ok >= 0.75 * pares.length ? "reproduce"
          : (pares.length - ok >= 0.75 * pares.length ? "NO REPRODUCE" : "no concluyente");
      }
      if (veredicto === "reproduce") aciertos++;
      if (veredicto === "NO REPRODUCE") encontra++;
      const flecha = c.esperado < 0 ? "debe mejorar" : c.esperado > 0 ? "debe empeorar" : "no debe cambiar";
      console.log(`\n  ${c.brazo} contra ${c.contra} (${flecha}):`
        + ` ${mB.toFixed(1)} → ${mA.toFixed(1)} (${(100 * rel).toFixed(0)}%),`
        + ` ${pares.filter(s => s === c.esperado).length}/${pares.length} semillas`);
      console.log(`  ${veredicto}`);
    }
  }
  console.log("─".repeat(78));
  console.log(`\nMARCADOR: ${aciertos}/${pruebas} desenlaces conocidos reproducidos`
    + (encontra ? `, ${encontra} contradicho(s)` : "") + ".");
  if (aciertos < pruebas) {
    console.log("\nMientras el marcador no esté completo, el modelo no tiene licencia para"
      + "\nordenar terapias que nadie ha probado: si yerra en las que ya se conocen, su"
      + "\nranking de las nuevas no es evidencia de nada.");
  }

  const OUT = str("--out", null);
  if (OUT) {
    const campos = ["tumor", "fun_frac_tumor", "fun_tumor_mm2", "til_tumor_mm2",
                    "kills_per_ctl_day", "disseminated"];
    const filas = [["modelo", "exChronic", "ensayo", "brazo", "seed", "rondas", ...campos].join(",")];
    for (const n of nombres) for (const b of Object.keys(res[n])) for (const r of res[n][b]) {
      filas.push([modelHash(), base.exChronic, n, b, r.seed, GENS,
                  ...campos.map(k => Number.isFinite(r[k]) ? r[k].toFixed(6) : "")].join(","));
    }
    fs.writeFileSync(OUT, filas.join("\n") + "\n");
    console.log(`\n✓ ${OUT}`);
  }
  process.exit(encontra ? 1 : 0);
}
