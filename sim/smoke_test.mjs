#!/usr/bin/env node
/**
 * Prueba de regresión del núcleo.
 *
 * Cada error que apareció en este modelo había estado produciendo un resultado que parecía
 * interpretable: una aptitud que premiaba acercarse, un control nulo que no podía matar, una
 * semilla de recidiva que no heredaba los rasgos mecánicos, una población que moría entera
 * cada ronda. Ninguno se manifestó como excepción. Por eso las comprobaciones de abajo miran
 * invariantes, no que el programa no truene.
 *
 *   node sim/smoke_test.mjs
 *
 * Sale con código 1 si alguna falla, para poder encadenarla en CI o antes de un commit.
 */
import path from "node:path";
import {fileURLToPath} from "node:url";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const m = await import(path.join(HERE, "core.mjs"));
const {runReplicate, S, TICK_S} = m;

let fallos = 0;
const check = (nombre, ok, detalle = "") => {
  console.log(`${ok ? "  ok  " : " FALLA"}  ${nombre}${detalle ? "  · " + detalle : ""}`);
  if (!ok) fallos++;
};
const finite = v => typeof v === "number" && Number.isFinite(v);

console.log("Invariantes del núcleo\n");

// 1. Reproducibilidad: es la base de todo barrido.
const a = runReplicate({seed: 123, generations: 4});
const b = runReplicate({seed: 123, generations: 4});
check("misma semilla da historial idéntico", JSON.stringify(a.hist) === JSON.stringify(b.hist));
const c = runReplicate({seed: 124, generations: 4});
check("semillas distintas divergen", JSON.stringify(a.hist) !== JSON.stringify(c.hist));

// 2. Sin NaN ni infinitos en lo que se reporta.
const campos = ["tumor", "kills", "kills_per_ctl_day", "tcr", "pd1", "mmp", "ifng",
                "squeeze", "cxcr4", "tumor_soft", "tumor_glyco", "frac_in_nest"];
let sucios = [];
for (const h of a.hist) for (const k of campos) if (!finite(h[k])) sucios.push(k);
check("sin NaN ni infinitos en los campos reportados", sucios.length === 0,
      sucios.length ? [...new Set(sucios)].join(", ") : "");

// 3. Los genes viven en [0,1]: si se salen, la mutación o la cruza están rotas.
const genes = ["tcr", "pd1", "mmp", "ifng", "squeeze", "cxcr4", "kchemo", "persist"];
const fuera = a.hist.flatMap(h => genes.filter(g => h[g] < -1e-9 || h[g] > 1 + 1e-9));
check("todos los genes dentro de [0,1]", fuera.length === 0, [...new Set(fuera)].join(", "));

// 4. La población no debe extinguirse por completo en cada ronda: si lo hace, el observable
//    espacial queda inmedible y la tasa por linfocito-hora pierde sentido.
const muertosSiempre = a.hist.every(h => h.dead >= 36);
check("sobrevive al menos un linfocito en alguna ronda", !muertosSiempre,
      muertosSiempre ? "los 36 mueren en todas las rondas" : "");

// 5. El observable espacial se puede medir.
const conDist = a.hist.filter(h => h.dist_n > 0).length;
check("la instantánea espacial tiene datos", conDist > 0, `${conDist}/${a.hist.length} rondas`);

// 6. La tasa de lisis cae en el rango medido in vivo (Halle 2016: 2–16 por día).
const kd = a.hist.slice(-2).reduce((s, h) => s + h.kills_per_ctl_day, 0) / 2;
check("lisis por linfocito por día dentro de 2–16", kd >= 2 && kd <= 16, kd.toFixed(2));

// 7. El control de selección apaga de verdad la lisis.
const sinInm = runReplicate({seed: 123, generations: 3, params: {immunity: 0}});
const lisis0 = sinInm.hist.reduce((s, h) => s + h.kills, 0);
check("immunity:0 impide toda lisis", lisis0 === 0, `lisis = ${lisis0}`);

// 8. Los rasgos mecánicos del tumor se heredan entre rondas: sin esto no hay inmunoedición
//    mecánica posible, y el bug es silencioso.
const alto = runReplicate({seed: 7, generations: 3, params: {glyco0: 0.9, soft0: 0.9}});
check("los rasgos mecánicos persisten entre rondas",
      alto.hist[alto.hist.length - 1].tumor_glyco > 0.5,
      `glicocálix final ${alto.hist[alto.hist.length - 1].tumor_glyco.toFixed(2)}`);

// 9. El reclutamiento ocurre: la población debe crecer por encima de la semilla inicial.
const reclutados = a.hist.map(h => h.n_agents);
check("hay extravasación durante la ronda", Math.max(...reclutados) > 8,
      `máximo ${Math.max(...reclutados)} agentes, semilla inicial 8`);
check("la densidad de linfocitos se reporta", a.hist.every(h => finite(h.til_mm2)));

// 10. Congelar los genomas los deja realmente quietos.
const froz = runReplicate({seed: 31, generations: 4, params: {evolve: 0}});
const g0 = froz.hist[0], gN = froz.hist[froz.hist.length - 1];
const quieto = genes.every(k => Math.abs(g0[k] - gN[k]) < 1e-9);
check("evolve:0 congela los genes", quieto);

// 11. Coherencia de unidades: la ronda dura lo que dice durar.
const horas = a.hist[0].ticks * TICK_S / 3600;
check("la ronda dura ~12.8 h", Math.abs(horas - 12.78) < 0.5, `${horas.toFixed(2)} h`);

// 12. Las fracciones son fracciones: frac_contacted dividía entre 36 genomas aunque hubiera
//     hasta 165 agentes, y salía entre 1 y 4.5.
check("frac_contacted dentro de [0,1]", a.hist.every(h => h.frac_contacted >= 0 && h.frac_contacted <= 1),
      a.hist.map(h => h.frac_contacted.toFixed(2)).join(" "));

// 13. En modo GA ningún genoma se descarta sin evaluar cuando hay agentes para todos.
const ga = runReplicate({seed: 5, generations: 3, preset: "tnbc", params: {clonal: 0}});
const malEval = ga.hist.filter(h => h.n_agents >= 36 && h.clones_eval < 36);
check("GA: todos los genomas evaluados si hay ≥36 agentes", malEval.length === 0,
      ga.hist.map(h => `${h.clones_eval}/${h.n_agents}`).join(" "));

// 14. Modo clonal: el repertorio suma 1 y el clon que más lisó crece más que la mediana.
{
  m.configure({preset: "tnbc", seed: 9}); S.genomes = null; m.initWorld();
  const n0 = new Map(S.genomes.map(g => [g, g.n]));
  while (!m.step());
  const tot = S.genomes.reduce((s, g) => s + g.n, 0);
  const sob = S.genomes.filter(g => n0.has(g));
  const ratio = g => g.n / n0.get(g);
  const top = sob.reduce((b, g) => (g.lastK > b.lastK ? g : b), sob[0]);
  const med = sob.map(ratio).sort((x, y) => x - y)[sob.length >> 1];
  check("clonal: el repertorio suma 1", Math.abs(tot - 1) < 1e-9, tot.toFixed(6));
  check("clonal: el clon con más lisis se expande", top.lastK > 0 && ratio(top) > med,
        `lisis ${top.lastK}, ×${ratio(top).toFixed(2)} contra mediana ×${med.toFixed(2)}`);
}

// 15. La quimiocina depende del IFN-γ: sin inducción el campo total es menor.
const chemoTotal = params => {
  m.configure({preset: "mel", seed: 4, params}); S.genomes = null; m.initWorld();
  for (let t = 0; t < 1200; t++) if (m.step()) break;
  return S.chemo.reduce((s, x) => s + x, 0);
};
const cOn = chemoTotal({}), cOff = chemoTotal({chemoIfn: 0});
check("la quimiocina responde al IFN-γ", cOn > 1.5 * cOff,
      `con inducción ${cOn.toFixed(0)}, sin ella ${cOff.toFixed(0)}`);

// 16. Tejido continuo: la ronda siguiente arranca con el tumor con que cerró la anterior.
const cont = runReplicate({seed: 12, generations: 2, preset: "pdac", params: {continuo: 1}});
check("continuo:1 conserva el tejido entre rondas",
      !cont.hist[0].cleared && cont.hist[1].init.n === cont.hist[0].tumor,
      `cierre ${cont.hist[0].tumor}, arranque ${cont.hist[1].init.n}`);

// 17. Compartimentos de imagen: densidades finitas y no negativas cuando hay tumor.
const dens = a.hist.filter(h => h.tumor > 0)
  .every(h => ["til_tumor_mm2", "til_margin_mm2", "til_stroma_mm2"].every(k => finite(h[k]) && h[k] >= 0));
check("densidad por compartimento (tumor, margen, estroma) medible", dens);

console.log(`\n${fallos === 0 ? "Todas las invariantes se cumplen." : fallos + " invariante(s) fallan."}`);
process.exit(fallos === 0 ? 0 : 1);
