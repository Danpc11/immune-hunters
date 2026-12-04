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

// 6. La tasa de lisis cae en el rango medido in vivo (Halle 2016: 2–16 por día, mediana ≈4.5).
//
// El rango se exige en los microambientes permisivos, que es donde se midió: Halle contó lisis
// in vivo en tejido linfoide, no en un tumor desmoplásico. Con la arquitectura glandular el
// preset de PDAC cae por debajo del rango, y eso es una predicción del modelo —en un estroma
// que fragmenta el epitelio y aleja al efector de su blanco, matar cuesta más— no una falla
// que haya que corregir ensanchando el umbral. Se reporta sin afirmarlo, para que se vea.
const tasaLisis = preset => {
  const r = runReplicate({seed: 123, generations: 5, preset});
  return r.hist.slice(-3).reduce((s, h) => s + h.kills_per_ctl_day, 0) / 3;
};
const kdMel = tasaLisis("mel"), kdTnbc = tasaLisis("tnbc"), kdPdac = tasaLisis("pdac");
check("lisis por linfocito por día dentro de 2–16 en los microambientes permisivos",
      kdMel >= 2 && kdMel <= 16 && kdTnbc >= 2 && kdTnbc <= 16,
      `mel ${kdMel.toFixed(2)}, tnbc ${kdTnbc.toFixed(2)} · pdac ${kdPdac.toFixed(2)}`
      + (kdPdac < 2 ? " (por debajo del rango: el estroma desmoplásico frena la lisis)" : ""));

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

// 15. La quimiocina depende del IFN-γ: sin inducción el pico local es menor.
//
// Se mide en el máximo del campo, no en su suma. La suma la domina la emisión basal de todas
// las células tumorales, de modo que depende del número de células y no del mecanismo: con la
// arquitectura glandular el preset tiene ~400 células en vez de 85 y la razón de totales cayó
// a 1.32 sin que la inducción hubiera cambiado. El IFN-γ actúa donde hay sinapsis, así que el
// pico local es lo que prueba el mecanismo.
const chemoPico = params => {
  m.configure({preset: "mel", seed: 4, params}); S.genomes = null; m.initWorld();
  for (let t = 0; t < 1200; t++) if (m.step()) break;
  let mx = 0; for (let i = 0; i < S.chemo.length; i++) if (S.chemo[i] > mx) mx = S.chemo[i];
  return mx;
};
const cOn = chemoPico({}), cOff = chemoPico({chemoIfn: 0});
check("la quimiocina responde al IFN-γ", cOn > 1.5 * cOff,
      `pico con inducción ${cOn.toFixed(1)}, sin ella ${cOff.toFixed(1)}`);

// 16. Tejido continuo: la ronda siguiente arranca con el tumor con que cerró la anterior.
const cont = runReplicate({seed: 12, generations: 2, preset: "pdac", params: {continuo: 1}});
check("continuo:1 conserva el tejido entre rondas",
      !cont.hist[0].cleared && cont.hist[1].init.n === cont.hist[0].tumor,
      `cierre ${cont.hist[0].tumor}, arranque ${cont.hist[1].init.n}`);

// 17. Compartimentos de imagen: densidades finitas y no negativas cuando hay tumor.
const dens = a.hist.filter(h => h.tumor > 0)
  .every(h => ["til_tumor_mm2", "til_margin_mm2", "til_stroma_mm2"].every(k => finite(h[k]) && h[k] >= 0));
check("densidad por compartimento (tumor, margen, estroma) medible", dens);

// 18. La vida del efector acorta la estancia media de los linfocitos en el tejido.
{
  const vida = params => {
    m.configure({preset: "mel", seed: 21, params}); S.genomes = null; m.initWorld();
    for (let t = 0; t < 1500; t++) if (m.step()) break;
    return S.agents.reduce((s, x) => s + x.aliveTicks, 0) / Math.max(1, S.agents.length); };
  const sin = vida({}), con = vida({lifeH: 3});
  check("lifeH acorta la estancia de los linfocitos", con < 0.8 * sin,
        `${(sin * TICK_S / 3600).toFixed(1)} h sin vida propia, ${(con * TICK_S / 3600).toFixed(1)} h con lifeH 3`);
}

// 19. El cruce del estroma se mide: fracción en [0,1] y tiempo no negativo cuando hay datos.
check("cruce del estroma medible",
      a.hist.every(h => h.cross_frac === null || (h.cross_frac >= 0 && h.cross_frac <= 1)) &&
      a.hist.every(h => h.cross_h === null || h.cross_h >= 0) &&
      a.hist.some(h => h.cross_frac !== null),
      a.hist.map(h => h.cross_frac === null ? "–" : `${h.cross_frac.toFixed(2)}@${(h.cross_h ?? 0).toFixed(1)}h`).join(" "));

// 20. La cohorte de cruce conserva a los que mueren sin llegar al tumor. Es la invariante que
// impide que vuelva el estimador sesgado: medir el cruce sobre los agentes vivos al cierre de
// la ronda retira del denominador justo a los que fracasaron, y cross_frac tiende a 1 por
// supervivencia. Con una vida del efector corta el fracaso tiene que verse.
{
  const corto = runReplicate({seed: 33, generations: 5, preset: "pdac",
                              params: {continuo: 1, evolve: 0, lifeH: 2}});
  const h = corto.hist[corto.hist.length - 1];
  check("la cohorte de cruce cuenta a los que mueren sin cruzar",
        h.cross_muerte > 0 && h.cross_frac < 1 && h.cross_n > h.n_agents,
        `cross_frac ${h.cross_frac.toFixed(2)}, muertos sin cruzar ${(h.cross_muerte * 100).toFixed(0)}%`
        + `, cohorte ${h.cross_n} contra ${h.n_agents} agentes vivos`);
}

// 21. La arquitectura glandular sobrevive al régimen continuo. Es la invariante que protege la
// corrección de raíz: con una masa confluente que engloba su vasculatura no hay estroma que
// cruzar y ningún parámetro de movilidad puede producir exclusión. Se comprueban las dos cosas
// que se perdían: que el área tumoral no se dispare entre rondas (los nidos no se fusionan) y
// que ningún vaso nazca dentro de un nido en el preset de PDAC.
{
  const r = runReplicate({seed: 77, generations: 8, preset: "pdac",
                          params: {continuo: 1, evolve: 0}});
  const a0 = r.hist[1].area_tumor_mm2, a1 = r.hist[r.hist.length - 1].area_tumor_mm2;
  check("la arquitectura glandular no se fusiona en régimen continuo", a1 < 1.6 * a0,
        `área tumoral ${a0.toFixed(3)} → ${a1.toFixed(3)} mm² en ${r.hist.length} rondas`);
  const dentro = S.vessels.filter(v => {
    let d = 1e9; for (const n of S.nidos) d = Math.min(d, Math.hypot(v.x - n.x, v.y - n.y) - n.r);
    return d < 0;
  }).length;
  check("en pdac ningún vaso nace dentro de un nido", dentro === 0,
        `${S.vessels.length} vasos, ${dentro} dentro del nido`);
}

console.log(`\n${fallos === 0 ? "Todas las invariantes se cumplen." : fallos + " invariante(s) fallan."}`);
process.exit(fallos === 0 ? 0 : 1);
