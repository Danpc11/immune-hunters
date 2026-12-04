#!/usr/bin/env node
/**
 * Arnés de barrido para el modelo de cazadores virtuales.
 *
 * Construye la rejilla de condiciones (preset × parámetros × semilla), reparte las
 * réplicas entre procesos y escribe un CSV ordenado, una fila por generación por réplica.
 *
 *   node sim/run.mjs --preset pdac --seeds 10 --generations 40 --out data/pdac.csv
 *   node sim/run.mjs --preset pdac --sweep stroma=0.2,0.5,0.9 --sweep antigen=0.2,0.5,0.8 \
 *        --seeds 8 --jobs 16 --out data/sweep.csv
 *   node sim/run.mjs --shard 3/40 ...        # una tarea de un job array de SLURM
 *
 * Opciones:
 *   --preset <p>           pdac | tnbc | mel            (default pdac)
 *   --sweep k=v1,v2,...    barre el parámetro k; repetible, hace producto cartesiano
 *   --seeds <n|a:b>        número de semillas (1..n) o rango a:b                 (default 10)
 *   --generations <n>      rondas de selección por réplica                       (default 40)
 *   --gen-ticks <n>        pasos por ronda                                       (default 2300)
 *   --jobs <n>             procesos en paralelo                                  (default nproc-1)
 *   --shard i/n           corre sólo la i-ésima de n particiones (1-indexado)
 *   --out <archivo>        CSV de salida                        (default data/sweep.csv)
 *   --champions <archivo>  JSONL con el genoma campeón de cada réplica (opcional)
 *   --quiet                sin barra de progreso
 */
import {fork} from "node:child_process";
import {availableParallelism} from "node:os";
import fs from "node:fs";
import path from "node:path";
import {fileURLToPath} from "node:url";
import {modelHash} from "./provenance.mjs";

const HERE = path.dirname(fileURLToPath(import.meta.url));

/* ---------- argumentos ---------- */
function parseArgs(argv) {
  const o = {preset: "pdac", sweep: {}, seeds: "10", generations: 40, genTicks: 2300,
             jobs: Math.max(1, availableParallelism() - 1), shard: null,
             out: "data/sweep.csv", champions: null, quiet: false};
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i], next = () => argv[++i];
    if (a === "--preset") o.preset = next();
    else if (a === "--sweep") {
      const [k, vs] = next().split("=");
      if (!vs) throw new Error(`--sweep espera k=v1,v2,...  (recibido: ${k})`);
      o.sweep[k] = vs.split(",").map(Number);
      if (o.sweep[k].some(Number.isNaN)) throw new Error(`valores no numéricos en --sweep ${k}`);
    }
    else if (a === "--seeds") o.seeds = next();
    else if (a === "--generations") o.generations = +next();
    else if (a === "--gen-ticks") o.genTicks = +next();
    else if (a === "--jobs") o.jobs = +next();
    else if (a === "--shard") o.shard = next();
    else if (a === "--out") o.out = next();
    else if (a === "--champions") o.champions = next();
    else if (a === "--quiet") o.quiet = true;
    else if (a === "--help" || a === "-h") {o.help = true;}
    else throw new Error(`opción desconocida: ${a}`);
  }
  return o;
}

function seedList(spec) {
  if (spec.includes(":")) {
    const [a, b] = spec.split(":").map(Number);
    return Array.from({length: b - a + 1}, (_, i) => a + i);
  }
  return Array.from({length: +spec}, (_, i) => i + 1);
}

/** Producto cartesiano de la rejilla de parámetros. */
function grid(sweep) {
  let out = [{}];
  for (const [k, vals] of Object.entries(sweep)) {
    const next = [];
    for (const base of out) for (const v of vals) next.push({...base, [k]: v});
    out = next;
  }
  return out;
}

/* ---------- columnas del CSV ---------- */
const COLS = ["preset", "replicate", "seed", "gen", "ticks", "hours", "cleared", "relapse",
              "tumor", "kills", "healthy_kills", "exhausted_dead", "fitness_best", "fitness_mean",
              "gene_tcr", "gene_pd1", "gene_mmp", "gene_ifng",
              "frac_mhc_loss", "frac_antigen_loss", "pdl1_surface", "pdl1_setpoint", "mhc_mean",
              "mem_pool", "mem_agents", "mem_match", "mem_kills", "naive_kills",
              "n_agents", "kills_per_ctl_day", "til_mm2", "til_tumor_mm2", "til_margin_mm2",
              "til_stroma_mm2", "infil_ratio", "til_frac_tumor", "clones_eval", "clonality", "top_clone",
              "gene_squeeze", "gene_cxcr4", "gene_kchemo", "gene_persist", "disseminated",
              "recruits_in", "recruits_out", "cross_n", "cross_frac", "cross_h"];

// valores ausentes (p. ej. sin tumor no hay compartimento tumoral) quedan como celda vacía
const num = v => (v === null || v === undefined || !Number.isFinite(v)) ? "" : (+v).toFixed(4);

export function rowsFor(task, hist, TICK_S) {
  const extra = Object.keys(task.params);
  return hist.map(h => {
    const r = [task.modelo, task.preset, task.replicate, task.seed, h.gen, h.ticks,
               (h.ticks * TICK_S / 3600).toFixed(3), h.cleared ? 1 : 0, h.relapse ? 1 : 0,
               h.tumor, h.kills, h.hk, h.dead,
               h.best.toFixed(4), h.mean.toFixed(4),
               h.tcr.toFixed(5), h.pd1.toFixed(5), h.mmp.toFixed(5), h.ifng.toFixed(5),
               h.loss.toFixed(5), h.noag.toFixed(5), h.pdl1.toFixed(5),
               (h.pdl1g ?? 0).toFixed(5), h.mhc.toFixed(5),
               h.mem_pool ?? 0, h.mem_agents ?? 0, (h.mem_match ?? 0).toFixed(4),
               h.mem_kills ?? 0, h.naive_kills ?? 0,
               h.n_agents, num(h.kills_per_ctl_day), num(h.til_mm2), num(h.til_tumor_mm2),
               num(h.til_margin_mm2), num(h.til_stroma_mm2), num(h.infil_ratio), num(h.til_frac_tumor),
               h.clones_eval ?? "", num(h.clonality), num(h.top_clone),
               num(h.squeeze), num(h.cxcr4), num(h.kchemo), num(h.persist), h.disseminated ?? "",
               h.recruits_in ?? "", h.recruits_out ?? "", h.cross_n ?? "", num(h.cross_frac), num(h.cross_h)];
    return r.concat(extra.map(k => task.params[k])).join(",");
  });
}

/* ---------- proceso hijo ---------- */
if (process.env.IH_WORKER === "1") {
  const {runReplicate, TICK_S} = await import(path.join(HERE, "core.mjs"));
  process.on("message", task => {
    if (task === "stop") return process.exit(0);
    const t0 = Date.now();
    const {hist, champion} = runReplicate({
      preset: task.preset, params: task.params, seed: task.seed,
      generations: task.generations, genTicks: task.genTicks,
    });
    process.send({rows: rowsFor(task, hist, TICK_S), champion, task, ms: Date.now() - t0});
  });
}

/* ---------- proceso padre ---------- */
else {
  const opt = parseArgs(process.argv.slice(2));
  if (opt.help) {
    console.log(fs.readFileSync(fileURLToPath(import.meta.url), "utf8")
      .split("*/")[0].replace(/^\/\*\*?/, "").replace(/^ \* ?/gm, ""));
    process.exit(0);
  }

  const seeds = seedList(opt.seeds);
  // Huella del núcleo en la primera columna, como en el resto de las salidas: sin ella nada
  // distingue un CSV del núcleo actual de uno producido por otra versión del modelo.
  const MH = modelHash();
  const cells = grid(opt.sweep);
  let tasks = [];
  let n = 0;
  for (const params of cells) for (const seed of seeds) {
    tasks.push({modelo: MH, preset: opt.preset, params, seed, replicate: n++,
                generations: opt.generations, genTicks: opt.genTicks});
  }
  if (opt.shard) {
    const [i, total] = opt.shard.split("/").map(Number);
    if (!(i >= 1 && i <= total)) throw new Error(`--shard fuera de rango: ${opt.shard}`);
    tasks = tasks.filter((_, k) => k % total === i - 1);
  }
  if (!tasks.length) {console.error("nada que correr"); process.exit(1);}

  const extra = Object.keys(opt.sweep);
  fs.mkdirSync(path.dirname(path.resolve(opt.out)), {recursive: true});
  const csv = fs.createWriteStream(opt.out);
  csv.write(["modelo", ...COLS, ...extra].join(",") + "\n");
  const champs = opt.champions ? fs.createWriteStream(opt.champions) : null;

  const jobs = Math.max(1, Math.min(opt.jobs, tasks.length));
  const t0 = Date.now();
  let done = 0, queue = tasks.slice();
  const log = m => {if (!opt.quiet) process.stderr.write(m);};
  log(`${tasks.length} réplicas · ${cells.length} condición(es) × ${seeds.length} semilla(s)`
    + ` · ${opt.generations} generaciones · ${jobs} proceso(s)\n`);

  await new Promise(resolve => {
    let live = 0;
    const workers = Array.from({length: jobs}, () => {
      const w = fork(fileURLToPath(import.meta.url), [], {env: {...process.env, IH_WORKER: "1"}});
      live++;
      w.on("message", msg => {
        csv.write(msg.rows.join("\n") + "\n");
        if (champs && msg.champion) {
          champs.write(JSON.stringify({preset: msg.task.preset, seed: msg.task.seed,
            params: msg.task.params, ...msg.champion}) + "\n");
        }
        done++;
        const el = (Date.now() - t0) / 1000;
        const eta = done ? (el / done) * (tasks.length - done) : 0;
        log(`\r  ${done}/${tasks.length} réplicas · ${el.toFixed(0)} s transcurridos`
          + ` · ETA ${eta.toFixed(0)} s   `);
        next(w);
      });
      w.on("exit", () => {if (--live === 0) resolve();});
      return w;
    });
    const next = w => {
      const t = queue.shift();
      if (t) w.send(t); else w.send("stop");
    };
    workers.forEach(next);
  });

  csv.end(); champs?.end();
  log(`\n✓ ${opt.out}${opt.champions ? " y " + opt.champions : ""}`
    + ` · ${((Date.now() - t0) / 1000).toFixed(0)} s\n`);
}
