#!/usr/bin/env node
/**
 * Validaciones de signo contra resultados publicados.
 *
 * No miden cuánto: miden en qué dirección. Son la barrera que un modelo del estroma del PDAC
 * tiene que pasar antes de que se le crea una predicción, porque cada una corresponde a un
 * experimento cuyo resultado ya se conoce y que el modelo no puede contradecir.
 *
 *   node analysis/signos.mjs --seeds 6 --generations 18 --last 6 --jobs 25
 *   node analysis/signos.mjs --prueba macrofagos --seeds 8
 *
 * Sale con código 1 si alguna prueba se pronuncia en contra, de modo que sirve de compuerta
 * antes de publicar una corrida.
 *
 * DOS DECISIONES DE MÉTODO, las dos aprendidas de errores:
 *
 *  evolve:0 en los dos brazos. Un paciente no evoluciona su repertorio durante la terapia, así
 *  que dejar que lo haga sobreestima la adaptación y puede invertir el signo de la intervención.
 *  La batería anterior (analysis/validate.mjs) comparaba intervenciones con el repertorio libre,
 *  en contra de la regla que el propio proyecto se había dado. Aquí los dos brazos van
 *  congelados y con las mismas semillas, de modo que la única diferencia es la intervención.
 *
 *  El veredicto exige consistencia entre semillas, no sólo una diferencia de medias. Con pocas
 *  réplicas una media puede moverse por ruido; si el signo no se repite en la mayoría de las
 *  semillas pareadas, la prueba sale "no concluyente", que es una respuesta y no un fallo.
 */
import {fork} from "node:child_process";
import fs from "node:fs";
import {availableParallelism} from "node:os";
import path from "node:path";
import {fileURLToPath} from "node:url";
import {modelHash} from "../sim/provenance.mjs";

const HERE = path.dirname(fileURLToPath(import.meta.url));
const argv = process.argv.slice(2);
const num = (f, d) => {const i = argv.indexOf(f); return i >= 0 ? +argv[i + 1] : d;};
const str = (f, d) => {const i = argv.indexOf(f); return i >= 0 ? argv[i + 1] : d;};

const media = a => {const v = a.filter(Number.isFinite); return v.length ? v.reduce((s, x) => s + x, 0) / v.length : NaN;};

/* ---------- Las pruebas ----------
 * `observable` es lo que se compara, `esperado` el signo que la literatura obliga a reproducir
 * (+1 = la intervención debe subirlo, −1 bajarlo, 0 = no debe cambiarlo de forma apreciable).
 */
const PRUEBAS = {
  macrofagos: {
    titulo: "Depletar macrófagos restaura la entrada al nido",
    fuente: "Peranzoni et al., PNAS 2018;115(17):E4041, doi 10.1073/pnas.1720948115. En "
      + "carcinoma de pulmón humano los macrófagos del estroma retienen a las CD8 con "
      + "interacciones de larga duración; bloquear CSF1R restaura migración e infiltración en "
      + "los nidos. Humano y ratón.",
    control: {}, intervencion: {macro: 0},
    observable: "til_frac_tumor", esperado: +1,
    matiz: "El mismo trabajo advierte que restaurar la migración NO erradicó el tumor, así que "
      + "la prueba acompañante es que el tumor no debe desplomarse.",
  },
  cxcr4: {
    titulo: "Bloquear CXCR4 mete linfocitos entre las células tumorales",
    fuente: "Feig et al., PNAS 2013;110(50):20212, doi 10.1073/pnas.1320318110. Las CAF FAP+ "
      + "son la fuente principal de CXCL12; AMD3100 induce acumulación rápida de T entre las "
      + "células tumorales y sinergiza con anti-PD-L1. Ratón.",
    control: {}, intervencion: {cxcr4block: 1},
    observable: "til_frac_tumor", esperado: +1,
  },
  estroma: {
    titulo: "Depletar el estroma no mejora el control del tumor",
    fuente: "Rhim et al., Cancer Cell 2014;25:735 (PMID 24856585); Özdemir et al., Cancer Cell "
      + "2014;25:719 (PMID 24856586); Chen et al., Cancer Cell 2021;39:548 (PMID 33667385): "
      + "quitar estroma, miofibroblastos o colágeno I acelera el tumor y, en Chen, además "
      + "REDUCE la infiltración de CD8. Los tres son de ratón.",
    control: {}, intervencion: {stroma: .14, xlink: .12, caf: .13},
    observable: "tumor", esperado: +1,
    matiz: "El signo exigido es sobre la carga tumoral: depletar no debe bajarla. Se reporta "
      + "también la diseminación, que es la vía por la que el confinamiento perdido se paga.",
  },
  hialuronico: {
    titulo: "Degradar la matriz sola no cambia el desenlace (HALO-301)",
    fuente: "Van Cutsem et al., J Clin Oncol 2020;38(27):3185, doi 10.1200/JCO.20.00590. "
      + "PEGPH20 + nab-paclitaxel/gemcitabina frente a placebo + AG en PDAC metastásico con "
      + "hialurónico alto, 492 pacientes: supervivencia global 11.2 frente a 11.5 meses "
      + "(HR 1.00, IC95% 0.80–1.27). Humano, fase III.",
    control: {}, intervencion: {stroma: .45},
    observable: "tumor", esperado: 0,
    matiz: "Degradar la matriz sin tocar nada más no debe producir un beneficio claro. Un "
      + "modelo que aquí 'cure' al paciente está contradiciendo un ensayo de fase III.",
  },
};

/* ---------- proceso hijo: una réplica ---------- */
if (process.env.IH_SIG_WORKER === "1") {
  const {runReplicate} = await import(path.join(HERE, "..", "sim", "core.mjs"));
  process.on("message", job => {
    if (job === "stop") return process.exit(0);
    try {
      const {params, seed, gens, last} = job;
      // evolve:0 en los dos brazos, ver cabecera.
      const {hist} = runReplicate({preset: "pdac", params: {...params, continuo: 1, evolve: 0},
                                   seed, generations: gens});
      const t = hist.slice(-last);
      process.send({...job, out: {
        til_frac_tumor: media(t.map(h => h.til_frac_tumor)),
        til_prox20: media(t.map(h => h.til_prox20)),
        til_tumor_mm2: media(t.map(h => h.til_tumor_mm2)),
        tumor: media(t.map(h => h.tumor)),
        kills_per_ctl_day: media(t.map(h => h.kills_per_ctl_day)),
        cross_h: media(t.map(h => h.cross_h)),
        disseminated: hist[hist.length - 1].disseminated,
      }});
    } catch (e) {
      process.send({...job, error: String(e && e.message || e)});
    }
  });
}

/* ---------- proceso padre ---------- */
else {
  const SEEDS = num("--seeds", 6), GENS = num("--generations", 16), LAST = num("--last", 5);
  const JOBS = Math.max(1, Math.min(num("--jobs", availableParallelism() - 1), 128));
  const solo = str("--prueba", null);
  const nombres = solo ? [solo] : Object.keys(PRUEBAS);
  for (const n of nombres) if (!PRUEBAS[n]) {
    console.error(`Prueba desconocida: ${n}. Hay: ${Object.keys(PRUEBAS).join(", ")}`);
    process.exit(2);
  }

  /* Un trabajo por brazo y semilla, deduplicado. Las cuatro pruebas comparten el mismo brazo de
   * control, y varias podrían compartir una intervención, así que correr una réplica por prueba
   * repetiría el control cuatro veces: con ocho semillas son 24 réplicas de más, cerca del 40%
   * del costo. Se corre cada combinación distinta de parámetros y semilla una sola vez y se
   * reparte el resultado a las pruebas que la pidan. Las semillas son las mismas en los dos
   * brazos, así que la comparación sigue siendo pareada y el ruido del microambiente se cancela
   * —de hecho el control compartido la hace más limpia, porque es literalmente la misma corrida.
   */
  const unicos = new Map();          // clave params|semilla → {params, seed, destinos:[...]}
  for (const n of nombres) for (const brazo of ["control", "intervencion"]) {
    const params = PRUEBAS[n][brazo];
    for (let s = 0; s < SEEDS; s++) {
      const seed = 4100 + s, clave = `${JSON.stringify(params)}|${seed}`;
      if (!unicos.has(clave)) unicos.set(clave, {params, seed, gens: GENS, last: LAST, destinos: []});
      unicos.get(clave).destinos.push({prueba: n, brazo});
    }
  }
  const trabajos = [...unicos.values()];
  const total = trabajos.length;
  const res = {};
  for (const n of nombres) res[n] = {control: [], intervencion: []};

  process.stderr.write(`${nombres.length} prueba(s) × 2 brazos × ${SEEDS} semillas = ${total}`
    + ` réplicas distintas (de ${nombres.length * 2 * SEEDS} pedidas; el resto se comparte)`
    + ` · ${GENS} rondas · repertorio congelado · ${JOBS} procesos\n`);
  let done = 0, fallidos = 0;
  const t0 = Date.now();
  const pend = trabajos.slice(), enCurso = new Map();

  await new Promise(resolve => {
    let live = 0;
    const siguiente = w => {const t = pend.shift(); if (t) {enCurso.set(w, t); w.send(t);} else w.send("stop");};
    const lanzar = () => {
      const w = fork(fileURLToPath(import.meta.url), [], {env: {...process.env, IH_SIG_WORKER: "1"}});
      live++;
      w.on("message", msg => {
        enCurso.delete(w);
        if (msg.error) {fallidos++;}
        else for (const d of msg.destinos) res[d.prueba][d.brazo].push({seed: msg.seed, ...msg.out});
        done++;
        const el = (Date.now() - t0) / 1000;
        process.stderr.write(`\r  ${done}/${total} · ${el.toFixed(0)} s`
          + ` · ETA ${((el / done) * (total - done)).toFixed(0)} s`
          + (fallidos ? ` · ${fallidos} fallidas` : "") + "   ");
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

  console.log(`\nValidaciones de signo · núcleo ${modelHash()} · ${SEEDS} semillas pareadas,`
    + ` ${GENS} rondas, repertorio congelado\n`);

  let encontra = 0, inciertas = 0;
  for (const n of nombres) {
    const P = PRUEBAS[n], C = res[n].control, I = res[n].intervencion;
    console.log("─".repeat(78));
    console.log(P.titulo);
    console.log("  " + P.fuente.replace(/(.{1,74})(\s|$)/g, "$1\n  ").trim());
    const obs = P.observable;
    const mc = media(C.map(r => r[obs])), mi = media(I.map(r => r[obs]));
    // Comparación pareada por semilla: el ruido del microambiente se cancela.
    const pares = C.map(c => {const i = I.find(x => x.seed === c.seed);
      return i ? Math.sign(i[obs] - c[obs]) : 0;}).filter(s => s !== 0);
    const suben = pares.filter(s => s > 0).length, bajan = pares.length - suben;
    const rel = mc !== 0 ? (mi - mc) / Math.abs(mc) : NaN;

    let veredicto;
    if (!pares.length) {veredicto = "sin datos"; inciertas++;}
    else if (P.esperado === 0) {
      // "no debe cambiar": se exige que el cambio relativo sea pequeño
      veredicto = Math.abs(rel) < 0.15 ? "a favor"
        : (pares.filter(s => s === Math.sign(rel)).length >= 0.75 * pares.length
           ? "EN CONTRA" : "no concluyente");
    } else {
      const deAcuerdo = pares.filter(s => s === P.esperado).length;
      veredicto = deAcuerdo >= 0.75 * pares.length ? "a favor"
        : (pares.length - deAcuerdo >= 0.75 * pares.length ? "EN CONTRA" : "no concluyente");
    }
    if (veredicto === "EN CONTRA") encontra++;
    if (veredicto === "no concluyente" || veredicto === "sin datos") inciertas++;

    const flecha = P.esperado > 0 ? "debe subir" : P.esperado < 0 ? "debe bajar" : "no debe cambiar";
    console.log(`\n  observable: ${obs}  (${flecha})`);
    console.log(`  control ${mc.toFixed(3)}  →  intervención ${mi.toFixed(3)}`
      + `   (${(100 * rel).toFixed(0)}%)`);
    console.log(`  semillas que suben ${suben}/${pares.length}, que bajan ${bajan}/${pares.length}`);
    /* Diferencias pareadas, de la más negativa a la más positiva. Vale la pena mirarlas: cuando
     * la media se mueve mucho y el signo se parte por la mitad, el efecto lo están cargando dos
     * o tres semillas y la media sola diría lo contrario que los datos. Reportar sólo la media
     * en ese caso es la forma más fácil de creerse un efecto que no está. */
    const deltas = C.map(c => {const i = I.find(x => x.seed === c.seed);
      return i ? i[obs] - c[obs] : null;}).filter(d => d !== null).sort((a, b) => a - b);
    if (deltas.length) {
      console.log(`  diferencias por semilla: ${deltas.map(d => d.toFixed(3)).join("  ")}`);
    }
    console.log(`  VEREDICTO: ${veredicto}`);
    if (veredicto === "no concluyente" && deltas.length && Math.abs(rel) > 0.05) {
      console.log("  Ojo: la media se mueve pero el signo no es consistente. El efecto lo"
        + " cargan\n  unas pocas semillas; la media sola afirmaría más de lo que hay.");
    }
    if (P.matiz) console.log("  " + P.matiz.replace(/(.{1,74})(\s|$)/g, "$1\n  ").trim());
    // contexto: lo que conviene mirar aunque no sea el observable juzgado
    const ctx = ["tumor", "til_frac_tumor", "kills_per_ctl_day", "disseminated"]
      .filter(k => k !== obs)
      .map(k => `${k} ${media(C.map(r => r[k])).toFixed(2)}→${media(I.map(r => r[k])).toFixed(2)}`);
    console.log("  contexto: " + ctx.join(" · "));
  }
  console.log("─".repeat(78));
  console.log(`\n${encontra} prueba(s) en contra, ${inciertas} no concluyente(s),`
    + ` ${nombres.length - encontra - inciertas} a favor.`);

  // Salida auditable: una fila por prueba, brazo y semilla, con la huella del núcleo. Permite
  // rehacer el veredicto sin volver a correr, y que nadie mezcle dos versiones del modelo.
  const OUT = str("--out", null);
  if (OUT) {
    const campos = ["til_frac_tumor", "til_prox20", "til_tumor_mm2", "tumor",
                    "kills_per_ctl_day", "cross_h", "disseminated"];
    const filas = [["modelo", "prueba", "brazo", "seed", "rondas", ...campos].join(",")];
    for (const n of nombres) for (const brazo of ["control", "intervencion"]) {
      for (const r of res[n][brazo]) {
        filas.push([modelHash(), n, brazo, r.seed, GENS,
                    ...campos.map(k => Number.isFinite(r[k]) ? r[k].toFixed(6) : "")].join(","));
      }
    }
    fs.writeFileSync(OUT, filas.join("\n") + "\n");
    console.log(`\n✓ ${OUT}`);
  }
  if (encontra) {
    console.log("\nUna prueba en contra no significa que el modelo esté roto, significa que no"
      + "\nse le puede creer una predicción en esa dirección hasta entenderlo. Súbele semillas"
      + "\nantes de concluir: con pocas réplicas el signo puede ser ruido.");
  }
  process.exit(encontra ? 1 : 0);
}
