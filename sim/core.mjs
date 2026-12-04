// Núcleo del modelo de Cazadores virtuales, sin DOM y con PRNG sembrado.
// Extraído automáticamente de web/index.html por tools/extract-core.py: no editar a mano,
// editar la página y volver a extraer, para que la figura y el cluster corran el mismo modelo.

let _s=1;
export function setSeed(s){_s=(s>>>0)||1;}
function rng(){                      // mulberry32: rápido, reproducible y suficiente aquí
  _s=(_s+0x6D2B79F5)>>>0;
  let t=_s;
  t=Math.imul(t^(t>>>15),t|1);
  t^=t+Math.imul(t^(t>>>7),t|61);
  return ((t^(t>>>14))>>>0)/4294967296;
}

const W=900,H=675,G=9,GX=100,GY=75,NG=GX*GY;      // 1 px = 1 µm
const B=25,BX=36,BY=27;                            // buckets
const NSENS=21,NREC=4,NIN=NSENS+NREC,NH=12,NOUT=5,NW=NIN*NH+NOUT*(NH+1);
const RSCAN=14;        // detección a escala de contacto
const POP=36,ELITE=4,NTREG=10;
const TICK_S=20;                                   // segundos por paso

/* ---------- Mecanobiología: constantes con fuente ----------
 * COL_MIN/MAX  densidad de colágeno en mg/mL que mapea ecm∈[0,1] (rango de Sadjadi 2020)
 * V0,VSLOPE    v(ρ)=V0−VSLOPE·ρ µm/min, ajuste a Sadjadi 2020 (10.2/7.2/5.4 a 2/4/5 mg/mL)
 * PORE0        sección de poro en matriz laxa, µm²
 * PORE_CRIT    sección crítica bajo la cual la migración se abole sin proteólisis
 *              ni deformación nuclear (Wolf 2013: 2–3 µm² en T-blasts)
 * DMG_HALF     vida media del daño subletal, min (Weigelin 2021: golpes útiles si <50 min)
 * DMG_HITS     golpes subletales necesarios para la muerte (Weigelin 2021: ≥3)
 */
const COL_MIN=1,COL_MAX=6,V0=13.4,VSLOPE=1.6;
const PORE0=28,PORE_CRIT=3.0,PORE_W=1.2;
const DMG_HALF=50,DMG_HITS=3;
const R_DIV=5.9,R_GROW=0.0100;     // radio de división y crecimiento por paso (µm).
// La fase de crecimiento dura (R_DIV−4.2)/R_GROW ≈ 170 pasos ≈ 57 min, coherente con el
// tiempo de duplicación efectivo una vez aplicada la aceleración declarada.
const PX_PER_TICK=TICK_S/60;                       // µm/min → px por paso

const PRESETS={
  // La arquitectura es parte del preset, no un detalle de implementación: lo que distingue al
  // PDAC del melanoma no es sólo cuánto colágeno hay, sino que el epitelio tumoral está
  // fragmentado en glándulas pequeñas dispersas en estroma en vez de formar una masa.
  //
  // `cap` va con la arquitectura y no al revés. El tope de 620 venía del modelo de masa única;
  // con nidos sembrados se le queda grande por un factor de dos y medio, y en régimen continuo
  // esa holgura se gasta en que las glándulas crezcan hasta fusionarse, que es exactamente lo
  // que la arquitectura trata de evitar. Cada preset lleva ahora la capacidad de carga que
  // corresponde a lo que siembra (pdac 228 células, tnbc 260, mel 312).
  pdac:{stroma:.90,caf:.85,vessel:.30,mhcLoss:.28,antigen:.40,pdl1:.35,tgf:.85,treg:.80,
    doublingH:72,tacs:.15,xlink:.80,icaf:.55,confine:.70,vesselIn:0,
    nidos:7,nidoUm:90,separaUm:40,lesionUm:240,mvd:28,macro:1.0,cap:300,
    note:"Glándulas pequeñas dispersas en estroma desmoplásico denso y entrecruzado, fibras en cápsula, CAFs abundantes con programa iCAF fuerte (CXCL12), vasos fuera del nido y comprimidos por estrés sólido."},
  tnbc:{stroma:.45,caf:.40,vessel:.70,mhcLoss:.22,antigen:.68,pdl1:.70,tgf:.45,treg:.55,
    doublingH:40,tacs:.55,xlink:.45,icaf:.40,confine:.40,vesselIn:.25,
    nidos:3,nidoUm:150,separaUm:30,lesionUm:200,mvd:45,macro:0.5,cap:420,
    note:"Proliferativo y bien irrigado, nidos grandes y pocos, fibras más radiales: la barrera principal es el agotamiento, no el acceso."},
  mel:{stroma:.18,caf:.15,vessel:.80,mhcLoss:.18,antigen:.95,pdl1:.55,tgf:.22,treg:.40,
    doublingH:48,tacs:.60,xlink:.20,icaf:.25,confine:.20,vesselIn:.40,
    nidos:2,nidoUm:190,separaUm:25,lesionUm:170,mvd:55,macro:0.25,cap:480,
    note:"Muy antigénico, poco estroma, masa casi confluente y bien irrigada: el caso caliente, control positivo."}
};
const SL=[
  ["stroma","Colágeno",0,1,.01,v=>v.toFixed(2)],
  ["xlink","Entrecruzado",0,1,.01,v=>v.toFixed(2)],
  ["tacs","Fibras radiales",0,1,.01,v=>v.toFixed(2)],
  ["caf","CAFs",0,1,.01,v=>v.toFixed(2)],
  ["icaf","Programa iCAF",0,1,.01,v=>v.toFixed(2)],
  ["confine","Confinamiento",0,1,.01,v=>v.toFixed(2)],
  ["vessel","Vascularidad",0,1,.01,v=>v.toFixed(2)],
  ["mhcLoss","Pérdida MHC-I",0,1,.01,v=>v.toFixed(2)],
  ["antigen","Antigenicidad",0,1,.01,v=>v.toFixed(2)],
  ["pdl1","PD-L1 basal",0,1,.01,v=>v.toFixed(2)],
  ["tgf","TGF-β",0,1,.01,v=>v.toFixed(2)],
  ["treg","Tregs",0,1,.01,v=>v.toFixed(2)],
  ["doublingH","Duplicación (h)",12,240,4,v=>v.toFixed(0)]
];
const NMEM=8;
let P=Object.assign({cap:620,genTicks:2300,memory:1,memBonus:1,agLoss:0.0050,
  accel:50,          // aceleración de la proliferación respecto al tiempo real, explícita
  // Modelo de agente por defecto: caminata persistente con sesgo quimiotáctico y arresto al
  // contacto, con ganancia y persistencia evolucionadas. Se eligió sobre el controlador
  // neuronal recurrente porque lo supera con claridad (analysis/policy_contest.mjs) y porque
  // ocho rasgos interpretables son calibrables, mientras que 365 pesos no lo son.
  policy:0,          // 1 = red neuronal recurrente (conservada para reproducir la comparación)
  recur:1,           // 0 = misma red sin memoria de trabajo (contexto forzado a cero)
  immunity:1,        // escala de eficacia efectora. 0 = linfocitos incapaces de lisar
                     // (control de selección); >1 = efectores más líticos
  // Reclutamiento: la infiltración es un flujo, no una dotación fija. Los efectores
  // extravasan de los vasos durante toda la ronda, a una tasa que depende de la perfusión
  // (un vaso comprimido por estrés sólido recluta menos), de la quimiocina local y de la
  // activación endotelial por IFN-γ. La densidad de linfocitos deja de ser un parámetro y
  // pasa a ser un resultado, que además es medible en imagen.
  /* Arquitectura del tejido. El PDAC convencional son glándulas infiltrantes de menos de
   * 500 µm embebidas en un estroma que ocupa el 40–80% del área; la masa confluente única que
   * había antes englobaba su propia vasculatura y hacía imposible la exclusión. */
  nidos:7,           // número de nidos tumorales sembrados en la lesión
  nidoUm:90,         // diámetro medio del nido, µm (se dispersa ±30% por nido)
  separaUm:40,       // separación mínima entre bordes de nidos: la banda estromal a cruzar
  lesionUm:240,      // radio de la lesión dentro del cual se dispersan los nidos, µm
  // Densidad microvascular, vasos/mm². PDAC resecado: 21–54 vasos/mm² por recuento de
  // microvasos CD34 (n=49). El número de vasos del campo sale de esta densidad por el área,
  // no de un entero elegido a mano.
  mvd:28,
  // Distancia mínima entre un vaso y el borde de cualquier nido, µm. En PDAC los vasos quedan
  // en el estroma desmoplásico, comprimidos y separados del epitelio tumoral.
  vesselClearUm:18,
  // Macrófagos perivasculares que retienen linfocitos (Peranzoni 2018). 0 = ninguno, que es el
  // brazo de control equivalente a depletar con anti-CSF1R.
  macro:1.0,
  // Probabilidad por paso de que un linfocito en contacto con un macrófago quede retenido, y
  // duración media de esa retención en minutos. La evidencia describe las interacciones como
  // "de larga duración" pero no da minutos: estos dos son parámetros libres, a calibrar.
  macroCapt:0.040,macroMin:25,
  vesselIn:0.35,     // fracción de vasos intratumorales, los que el estrés puede colapsar
  recruit:0.022,     // escala de la tasa de extravasación por vaso y por paso
  // Anergia endotelial: los vasos intratumorales expresan menos moléculas de adhesión
  // (ICAM-1, VCAM-1) bajo VEGF, y el IFN-γ la revierte (Griffioen et al., Cancer Res 1996).
  // 0 = sin anergia; 1 = el vaso intratumoral no recluta salvo con IFN-γ local.
  anergy:0.70,
  // Un vaso a esta distancia del borde tumoral o dentro (µm) cuenta como cooptado y anérgico.
  // Negativo desactiva la cooptación: sólo los vasos intratumorales de origen son anérgicos.
  cooptUm:10,
  // Vida del efector en el tejido con escala propia, en horas: además del gasto energético,
  // cada linfocito muere o sale del tejido con tasa 1/lifeH. 0 = sólo el gasto energético.
  // Con tejido continuo fija el estado estacionario entre influjo y pérdida.
  lifeH:0,
  // Desprendimiento: tras dwellMin minutos en sinapsis sin un golpe lítico, el linfocito se
  // suelta, gira y durante refractMin minutos no vuelve a detenerse por contacto. Las sinapsis
  // no cognadas o sin éxito duran minutos, no horas. 0 = sin desprendimiento.
  dwellMin:0,refractMin:15,
  // Ventana de seguimiento del cruce del estroma, en horas: un linfocito que entró lejos del
  // tumor cuenta como no-cruzador una vez transcurrida esta ventana sin contacto. Fija qué
  // significa cross_frac, y debe igualar la ventana de la medición con la que se compara.
  // 0 = la duración de la ronda.
  crossWindowH:0,
  // En colágeno la guía por contacto anula la quimiotaxis: los linfocitos activados migran en
  // colágeno pero dejan de seguir el gradiente de quimiocina (Hartmann 2014). El sesgo
  // quimiotáctico se multiplica por 1 − guideChemo·ecm. 0 = quimiotaxis independiente de la matriz.
  guideChemo:0,
  nSeed:8,           // efectores presentes al inicio de la ronda
  maxAgents:150,     // tope por costo de cómputo; si se satura, la densidad queda censurada
  burn:0.35,         // escala del gasto energético del linfocito
  invRate:0.00030,   // propensión invasiva basal al soltarse el confinamiento
  // Migrar o dividirse (go-or-grow): la célula en estado invasivo no prolifera, y vuelve al
  // estado epitelial a tasa metRate por paso (vida media ≈ 0.69/metRate pasos; 0.002 ≈ 2 h).
  // Sin esto, con tejido continuo las invasivas seguían dividiéndose y formaban un halo
  // difuso que rodeaba todos los vasos, de modo que el estroma dejaba de existir como barrera.
  goOrGrow:1,metRate:0.0020,
  pressCrit:1.0,     // presión por encima de la cual una célula tumoral deja de dividirse
  // Tensión de fluencia de la matriz: fuerza por debajo de la cual el estroma resiste el
  // desplazamiento de una célula sin ceder, escalada por densidad y entrecruzado. Es lo que
  // confina la glándula y permite que la presión llegue al crítico de inhibición por contacto.
  ecmYield:0.35,
  // Resistencia de matriz (densidad × entrecruzado) por encima de la cual la célula tumoral no
  // consigue sitio para colocar a su hija. Es lo que confina la glándula frente a la expansión
  // por mitosis. Subirlo deja crecer la masa; bajarlo congela el nido en su tamaño sembrado.
  ecmBlock:0.45,
  // Membrana basal periglandular: probabilidad de que el borde de la glándula rechace a un
  // linfocito que intenta entrar, antes de descontar su proteólisis. 0 = sin membrana (el
  // comportamiento anterior), 1 = sólo entra quien tiene mmp alta. Es el único mecanismo
  // probado que actúa sobre la ENTRADA al nido y no sobre el tránsito por el estroma.
  bm:0,
  /* Agotamiento crónico por paso, escalado por TGF-β e hipoxia locales. 0 reproduce el
   * comportamiento anterior, en el que sólo la sinapsis con PD-L1 agotaba. El término de
   * recuperación es 0.00035 por paso, así que por debajo de ese orden no hay acumulación neta:
   * el umbral está dentro del rango de barrido, no fuera. */
  exChronic:0,
  // Probabilidad por paso de que un efector no comprometido salga del tejido. 0.00012 ≈ una
  // residencia mediana de unas 16 h. 0 reproduce el comportamiento anterior, sin salida.
  egress:0,
  // Agotamiento por encima del cual el linfocito deja de contar como funcional en los
  // observables. No altera la dinámica: sólo define qué se cuenta, como lo define el umbral de
  // positividad de un marcador en un multiplex.
  exFunc:0.5,
  // Minutos de rearme tras una lisis, durante los cuales el linfocito no puede volver a
  // enganchar y se desplaza. 0 reproduce el comportamiento anterior, en el que el nido era un
  // estado absorbente. Recargar gránulos líticos lleva minutos en un CTL real.
  rearmMin:0,
  /* Recuperación basal de energía por paso, escalada por la oxigenación local. Sin ella la
   * energía del linfocito sólo subía al matar (+0.10 por lisis) y todo lo demás la drenaba, de
   * modo que el que no alcanzaba una célula tumoral se quedaba sin energía en unas horas: el
   * estroma era una zona de inanición y el nido el único comedero. Eso fijaba la distribución
   * espacial estacionaria por supervivencia y no por movilidad, y explica por qué ningún
   * mecanismo de barrera, retención o quimiocina la movía. Un linfocito en el estroma no se
   * muere de hambre por no haber matado. 0 reproduce el comportamiento anterior. */
  feed:0,
  soft0:0.30,glyco0:0.20,   // rasgos mecánicos iniciales del tumor
  wHealthy:3,        // peso del daño al epitelio sano en la aptitud, explícito y barrible
  cxcr4block:0,      // 1 = bloqueo tipo AMD3100: anula la retención por CXCL12
  // 1 = bloqueo de punto de control tipo anti-PD-1/PD-L1: corta la vía por la que PD-L1 del
  // tumor agota al linfocito en la sinapsis. Es el mando con el que se simula la terapia, y el
  // modelo debe reproducir que en monoterapia NO funciona en PDAC.
  pd1block:0,
  evolve:1,          // 0 = repertorio congelado. Obligatorio al probar intervenciones:
                     // un paciente no puede evolucionar su repertorio en semanas, así que
                     // dejar evolucionar durante la terapia sobreestima la adaptación.
  // Dinámica del repertorio entre rondas. clonal=1: expansión y contracción clonal, cada
  // clon tiene una frecuencia en el repertorio circulante, se recluta en proporción a ella,
  // se expande por cada lisis que logran sus células y se contrae sin estímulo; la tolerancia
  // periférica elimina a los que dañan epitelio sano. clonal=0: algoritmo genético con élite y
  // torneo, conservado para reproducir resultados anteriores.
  clonal:1,
  expand:0.0040,     // frecuencia que gana un clon por cada lisis de sus células
  contract:0.15,     // contracción por ronda de un clon efector sin estímulo
  memContract:0.03,  // contracción por ronda de un clon con memoria: la memoria es longeva
  nNaive:2,          // clones naíf nuevos por ronda (salida tímica)
  nVariant:2,        // subclones por ronda que diversifican el fenotipo de los que se expanden
  // Quimiocina CXCL9/10. Es inducida por IFN-γ, no un atributo de toda célula tumoral: con
  // emisión constante el tumor frío atraía igual que el caliente. chemoBasal es la emisión sin
  // inflamación y chemoIfn la que añade el IFN-γ local de las sinapsis.
  chemoBasal:0.30,
  // Fracción de la extravasación que no depende de CXCL9/10. 0 reproduce el comportamiento
  // anterior, en el que apagar la quimiocina vaciaba el tejido en vez de enfriarlo.
  recruitFloor:0,
  chemoIfn:1.50,
  // Tejido continuo. continuo=1: la ronda cierra la actualización del repertorio pero el
  // tejido sigue (tumor, estroma remodelado, efectores vivos). La distribución espacial de
  // los linfocitos puede entonces llegar a estado estacionario entre influjo y muerte, que es
  // lo que se mide en imagen. continuo=0: cada ronda reinicia el tejido desde la recidiva.
  continuo:0
},PRESETS.pdac);
let Pnext=Object.assign({},P);

const S={
  ecm:new Float32Array(NG),ecm0:new Float32Array(NG),ecmBase:new Float32Array(NG),
  xl:new Float32Array(NG),
  chemo:new Float32Array(NG),cxcl12:new Float32Array(NG),
  tgf:new Float32Array(NG),ifng:new Float32Array(NG),oxy:new Float32Array(NG),
  perf:new Float32Array(NG),stress:new Float32Array(NG),supp:new Float32Array(NG),
  fibA:new Float32Array(NG),fibS:new Float32Array(NG),
  dnido:new Float32Array(NG),      // µm al borde del nido sembrado más cercano (negativo dentro)
  tmp:new Float32Array(NG),
  cells:[],cafs:[],vessels:[],agents:[],tregs:[],macs:[],nidos:[],fade:[],
  seed:null,relapse:false,snapshot:null,
  memory:[],disseminated:0,
  // Cohorte de cruce: un registro por linfocito que entró lejos del tumor, que sobrevive a su
  // muerte. Sin esto el cruce se medía sólo sobre los agentes vivos al cierre de la ronda, y
  // los que murieron sin llegar desaparecían del denominador.
  cohorte:[],
  bk:Array.from({length:BX*BY},()=>[]),
  tick:0,gen:0,hist:[],genomes:null,champ:null,comp0:null
};
const clamp=(x,a,b)=>x<a?a:x>b?b:x;
function gauss(){let u=0;while(!u)u=rng();return Math.sqrt(-2*Math.log(u))*Math.cos(2*Math.PI*rng())}
const gi=(x,y)=>clamp((y/G)|0,0,GY-1)*GX+clamp((x/G)|0,0,GX-1);
const bidx=(x,y)=>clamp((y/B)|0,0,BY-1)*BX+clamp((x/B)|0,0,BX-1);
function forNear(x,y,r,fn){
  const i0=clamp(((x-r)/B)|0,0,BX-1),i1=clamp(((x+r)/B)|0,0,BX-1);
  const j0=clamp(((y-r)/B)|0,0,BY-1),j1=clamp(((y+r)/B)|0,0,BY-1);
  for(let j=j0;j<=j1;j++)for(let i=i0;i<=i1;i++){const b=S.bk[j*BX+i];for(let k=0;k<b.length;k++)fn(b[k]);}
}
const chemoAt=(x,y)=>S.chemo[gi(x,y)];
const cxclAt=(x,y)=>S.cxcl12[gi(x,y)];
const tgfAt=(x,y)=>Math.tanh(S.tgf[gi(x,y)]*0.5);

/* ---------- Leyes mecánicas ---------- */
const colMgml=e=>COL_MIN+(COL_MAX-COL_MIN)*e;              // ecm → mg/mL
/** Velocidad libre de un linfocito en colágeno de densidad e, en px/paso (Sadjadi 2020). */
const vFree=e=>Math.max(0.5,V0-VSLOPE*colMgml(e))*PX_PER_TICK;
/** Sección de poro efectiva, µm²: la matriz densa y entrecruzada la cierra; la MMP la abre. */
/* La proteólisis reduce la densidad efectiva del colágeno, no añade una apertura constante:
 * con el término aditivo anterior, secretar MMP abría la barrera aunque la matriz fuera
 * arbitrariamente densa, que es justo lo que el límite de Wolf 2013 dice que no ocurre. */
const poreArea=(e,xl,mmp)=>{
  const eEff=Math.max(0,e*(1-0.62*mmp));
  return PORE0*Math.pow(Math.max(0,1-eEff),2)/(1+1.5*xl*(1-0.5*mmp));
};
/** Puerta estérica de Wolf 2013: por debajo de la sección crítica la migración se abole.
 *  La deformabilidad nuclear baja ese umbral; la proteólisis ensancha el poro. */
const poreGate=(A,squeeze)=>{
  const s=1/(1+Math.exp(-(A-PORE_CRIT*(1-0.65*squeeze))/PORE_W));
  // La sigmoide sola nunca llega a cero: con sección nula seguiría dejando pasar ~29%, lo que
  // contradice el límite físico. El factor de abajo la cierra de verdad cuando no hay poro.
  return s*Math.min(1,A/PORE_CRIT);
};
/** Rigidez local en kPa: páncreas normal ~1–2, PDAC desmoplásico ~10. */
const stiffness=k=>0.8+10*S.ecm[k]*(0.5+0.5*S.xl[k]);
/* ===================== Genomas ===================== */
function newGenome(){
  const w=new Float32Array(NW);for(let i=0;i<NW;i++)w[i]=gauss()*0.6;
  return {w,tcr:rng(),pd1:rng(),mmp:rng(),ifng:rng(),
    squeeze:rng(),      // deformabilidad nuclear y tracción: cruzar poros estrechos
    cxcr4:rng(),        // sensibilidad a CXCL12: alta = retenido en el estroma
    kchemo:rng(),       // ganancia quimiotáctica   ┐ sólo se expresan en la política
    persist:rng(),      // persistencia direccional ┘ simple, para que compita optimizada
    n:1/POP};                   // frecuencia del clon en el repertorio circulante
}
const GENES=["tcr","pd1","mmp","ifng","squeeze","cxcr4","kchemo","persist"];
const cloneG=g=>{const c={w:new Float32Array(g.w),n:g.n??1/POP};for(const k of GENES)c[k]=g[k];return c};
/** Subclon: mismo programa con variación fenotípica pequeña (diferenciación, no mutación del TCR). */
function variantOf(g){
  const c=cloneG(g);
  for(const k of GENES)c[k]=clamp(c[k]+gauss()*0.04,0,1);
  for(let i=0;i<NW;i++)if(rng()<0.08)c.w[i]+=gauss()*0.35;
  return c;
}
/**
 * Clon que llega del repertorio circulante. En modo clonal, en proporción a su frecuencia.
 * En modo GA, de una baraja: cada genoma recibe el mismo número de oportunidades, de modo que
 * ninguno se descarta sin haber sido evaluado (con muestreo uniforme, hasta 10 de 36 genomas
 * nunca llegaban al tejido en una ronda de PDAC y desaparecían sin aptitud).
 */
function pickClone(){
  const gs=S.genomes;
  if(P.clonal){
    let tot=0;for(const g of gs)tot+=g.n;
    let u=rng()*tot;
    for(const g of gs){u-=g.n;if(u<=0)return g}
    return gs[gs.length-1];
  }
  if(!S.deck||!S.deck.length){
    S.deck=gs.map((_,i)=>i);
    for(let i=S.deck.length-1;i>0;i--){const j=rng()*(i+1)|0;[S.deck[i],S.deck[j]]=[S.deck[j],S.deck[i]];}
  }
  return gs[S.deck.pop()];
}

function spawnPoint(){
  if(S.vessels.length){
    const v=S.vessels[rng()*S.vessels.length|0],a=rng()*6.283,r=v.r*rng();
    return {x:clamp(v.x+r*Math.cos(a),5,W-5),y:clamp(v.y+r*Math.sin(a),5,H-5)};
  }
  return {x:rng()*W,y:rng()*H};
}
/**
 * Emparejamiento entre lo que un clon de memoria lisó en su momento y el tumor de ahora.
 * Si el tumor perdió el antígeno contra el que se formó la memoria, esto cae y
 * la respuesta secundaria deja de tener ventaja.
 */
function memMatch(mem,comp){
  if(!mem)return 0;
  const curAg=Math.max(0,1-comp.noag-comp.loss);
  // Memoria tipo T: estrictamente dependiente de que el antígeno contra el que se formó
  // siga presentado sobre MHC-I. Si el tumor lo perdió, esta componente vale cero.
  const agOk=mem.spec.ag>0.05?clamp(curAg/mem.spec.ag,0,1):0;
  const mhcOk=mem.spec.mhc>0.05?clamp(comp.mhc/mem.spec.mhc,0,1):1;
  const specific=agOk*mhcOk;
  // Memoria entrenada tipo NK: real pero débil, y no depende del antígeno.
  const trained=0.25*clamp(1-comp.mhc/0.95,0,1);
  const t=mem.g.tcr;
  return clamp(t*specific+(1-t)*trained,0,1)*mem.strength;
}
function makeAgent(g,vessel){
  let origen="periferico";
  // memBonus=0 recluta los mismos clones pero sin ventaja secundaria: control para separar
  // la persistencia clonal (son genomas probados) de la memoria propiamente dicha.
  const m=memMatch(g.mem,S.comp0||{noag:0,loss:0,mhc:MHC0})*(P.memBonus??1);
  let p;
  if(m>0&&rng()<m){origen="residente"; // memoria residente: ya está en el tejido
    const a0=rng()*6.283,r=P.lesionUm*(0.35+0.65*rng());
    p={x:clamp(W/2+r*Math.cos(a0),5,W-5),y:clamp(H/2+r*Math.sin(a0),5,H-5)};
  }else if(vessel){origen=vessel.intra?"intratumoral":"periferico";
    const a1=rng()*6.283,r1=vessel.r*rng();
    p={x:clamp(vessel.x+r1*Math.cos(a1),5,W-5),y:clamp(vessel.y+r1*Math.sin(a1),5,H-5)};
  }else p=spawnPoint();
  const a={g,x:p.x,y:p.y,h:rng()*6.283,e:1,ex:0,eng:0,tgt:null,
    kills:0,hits:0,hk:0,aliveTicks:0,dead:false,out:new Float32Array(NOUT),
    ctx:new Float32Array(NREC),                  // memoria de trabajo, se realimenta cada paso
    mem:m,origen,                                // 0 = naíf; >0 = respuesta secundaria
    born:S.T||0,tFirst:null,                     // paso de llegada y del primer contacto tumoral
    d0:S.sd?S.sd[gi(p.x,p.y)]:null,              // µm al borde tumoral al llegar
    fail:0,refr:0,held:0,                        // sinapsis sin golpe, refractario y retención
    ks_n:0,ks_ag:0,ks_mhc:0,                     // fenotipo de lo que va lisando
    rec:null,                                    // su registro en la cohorte de cruce
    auto:0.42*(1-g.pd1)*(1-g.pd1),trail:[]};
  // Entra en la cohorte de cruce el que llega a más de CROSS_D0 µm del borde: su destino se
  // registra fuera del agente, de modo que muera o no, sigue contando en el denominador.
  if(a.d0!==null&&a.d0!==undefined&&a.d0>CROSS_D0){
    // x0,y0 permiten separar al linfocito que camina hasta el tumor del que espera a que el
    // tumor lo alcance: si el desplazamiento propio es mucho menor que d0, lo que se movió fue
    // el borde. Sin esa separación el tiempo de cruce mide invasión, no migración.
    a.rec={t0:a.born,d0:a.d0,x0:a.x,y0:a.y,tc:null,desp:null,tEnd:null};
    S.cohorte.push(a.rec);
  }
  return a;
}
const CROSS_D0=30;        // µm al borde tumoral que definen "lejos" al entrar
const CROSS_RONDAS=3;     // rondas que conserva la ventana móvil de la cohorte
/** Cierra el registro de cruce de un linfocito que muere o sale del tejido. */
function matarAgente(a){
  a.e=0;a.dead=true;
  if(a.rec&&a.rec.tEnd===null)a.rec.tEnd=S.T||0;
}
// MHC-I: mhcGene irreversible (escape genético); mhc = nivel presentado, inducible por IFN-γ
const MHC0=0.75;   // presentación basal de MHC-I sin IFN-γ
/* Rasgos mecánicos del tumor, heredables y bajo selección, igual que los moleculares:
 *  soft   blandura cortical. Las células con menos actomiosina resisten mejor la lisis
 *         (Tello-Lafoz et al., Immunity 2021) y se deforman mejor para invadir, pero se
 *         comprimen más y dejan de dividirse antes bajo presión.
 *  glyco  grosor del glicocálix. Estorba físicamente la sinapsis inmunológica (mecánica
 *         del glicocálix, Paszek), al precio de un radio efectivo mayor. */
const newCancer=(x,y,mhcGene,ag,pdl1g,soft=0.3,glyco=0.2)=>({k:1,x,y,
  mhcGene,mhc:mhcGene?MHC0:0,ag,pdl1g,pdl1:pdl1g,soft,glyco,
  r:4.2,fx:0,fy:0,press:0,alive:true,dy:0,dmg:0});

/* ===================== Inicialización ===================== */
function initWorld(){
  S.sd=null;            // el campo de distancia al tumor es del tejido anterior
  P=Object.assign({},Pnext);
  const cx=W/2,cy=H/2;
  S.cells=[];S.cafs=[];S.vessels=[];S.tregs=[];S.macs=[];S.fade=[];
  S.tick=0;S.disseminated=0;S.egresos=0;S.snapshot=null;
  S.cohorte=[];         // tejido nuevo: la cohorte de cruce del anterior no aplica

  /* ---------- Arquitectura: nidos discretos embebidos en estroma ----------
   * El PDAC convencional son glándulas infiltrantes de menos de 500 µm —decenas a ~200 µm en
   * la mayoría de los casos; la variante de conducto grande es <10% de los PDAC— dispersas en
   * un estroma que ocupa el 40–80% del área del tejido. No es una masa confluente.
   *
   * La diferencia no es cosmética. Con una masa única el tumor crece hasta englobar su propia
   * vasculatura, el linfocito se deposita dentro del nido y no queda estroma que cruzar: el
   * compartimento de 50–150 µm quedaba vacío porque nadie lo habitaba, no porque nadie lo
   * atravesara, y ningún parámetro de movilidad podía producir exclusión. Con nidos separados
   * por bandas de estroma, el linfocito aterriza en el estroma y la barrera tiene dónde actuar.
   */
  const LES=P.lesionUm, RN=P.nidoUm/2;       // radio de la lesión y radio de cada nido
  const nidos=[];
  for(let i=0,intentos=0;i<P.nidos&&intentos<600;intentos++){
    const a=rng()*6.283,r=LES*Math.sqrt(rng());
    const x=cx+r*Math.cos(a),y=cy+r*Math.sin(a);
    const rn=RN*(0.7+0.6*rng());     // dispersión de tamaños, como en la histología
    if(x<rn+25||x>W-rn-25||y<rn+25||y>H-rn-25)continue;
    // separación mínima entre bordes: es la banda estromal que el linfocito tendrá que cruzar
    if(nidos.some(n=>Math.hypot(n.x-x,n.y-y)<n.r+rn+P.separaUm))continue;
    nidos.push({x,y,r:rn});i++;
  }
  if(!nidos.length)nidos.push({x:cx,y:cy,r:RN});
  S.nidos=nidos;
  /** Distancia al borde del nido más cercano (negativa dentro de un nido). */
  const dNido=(x,y)=>{let m=1e9;for(const n of nidos)m=Math.min(m,Math.hypot(x-n.x,y-n.y)-n.r);return m;};
  /** Ángulo radial respecto al nido más cercano: la cápsula se orienta nido por nido. */
  const aNido=(x,y)=>{let m=1e9,b=nidos[0];
    for(const n of nidos){const d=Math.hypot(x-n.x,y-n.y)-n.r;if(d<m){m=d;b=n;}}
    return Math.atan2(y-b.y,x-b.x);};

  /* ---------- Vasos: en el estroma, nunca dentro del nido ----------
   * La densidad microvascular sale de MVD medida en PDAC resecado (21–54 vasos/mm² por CD34),
   * así que el número de vasos ya no es un entero arbitrario sino el área del campo por una
   * densidad citable. Y se alojan a `vesselClearUm` del borde de cualquier nido: en PDAC los
   * vasos quedan comprimidos en el estroma desmoplásico, separados del epitelio tumoral.
   * `vesselIn` conserva la fracción que sí nace intratumoral, para poder barrerla.
   */
  const nv=Math.max(1,Math.round(P.mvd*(W*H)/1e6*(0.4+1.2*P.vessel)));
  const nIn=Math.round(nv*P.vesselIn);
  for(let i=0;i<nv;i++){
    let x=0,y=0,ok=false;
    for(let t=0;t<200&&!ok;t++){
      const a=rng()*6.283,r=(LES+170)*Math.sqrt(rng());
      x=clamp(cx+r*Math.cos(a),20,W-20);y=clamp(cy+r*Math.sin(a),20,H-20);
      const d=dNido(x,y);
      ok=i<nIn?d<-6:d>P.vesselClearUm;
    }
    S.vessels.push({x,y,r:(i<nIn?6:9)+rng()*7,intra:i<nIn});
  }
  /* ---------- CAFs: en el estroma entre los nidos ---------- */
  const nc=Math.round(110*P.caf);
  for(let i=0;i<nc;i++){
    let x=0,y=0;
    for(let t=0;t<60;t++){
      const a=rng()*6.283,r=(LES+90)*Math.sqrt(rng());
      x=clamp(cx+r*Math.cos(a),4,W-4);y=clamp(cy+r*Math.sin(a),4,H-4);
      if(dNido(x,y)>2)break;
    }
    S.cafs.push({x,y,ph:rng()*6.283,
      my:clamp(1-P.icaf+gauss()*0.15,0,1)});      // 1 = myCAF (colágeno), 0 = iCAF (CXCL12)
  }
  /* ---------- Macrófagos perivasculares ----------
   * Peranzoni 2018 (PNAS): en el estroma de carcinoma humano los macrófagos retienen a las CD8
   * con interacciones de larga duración, y depletarlos (anti-CSF1R) restaura la migración y la
   * entrada a los nidos. Se siembran junto a los vasos, que es donde se describen.
   */
  const nm=Math.round(P.macro*S.vessels.length*3);
  for(let i=0;i<nm;i++){
    const v=S.vessels[rng()*S.vessels.length|0];
    const a=rng()*6.283,r=10+rng()*55;
    S.macs.push({x:clamp(v.x+r*Math.cos(a),5,W-5),y:clamp(v.y+r*Math.sin(a),5,H-5),
      h:rng()*6.283});
  }
  /* ---------- Matriz: densa en el estroma, laxa dentro de los nidos ----------
   * tacs=0 → fibras tangenciales al nido (cápsula tipo TACS-2, atrapan al linfocito dando vueltas)
   * tacs=1 → fibras radiales (tipo TACS-3, autopistas que entran y salen del nido)
   * La orientación se toma respecto al nido más cercano, así que cada nido lleva su cápsula.
   */
  for(let jj=0;jj<GY;jj++)for(let ii=0;ii<GX;ii++){
    const x=(ii+.5)*G,y=(jj+.5)*G,k=jj*GX+ii;
    const dn=dNido(x,y);                                   // <0 dentro de un nido
    const dl=Math.hypot(x-cx,y-cy)-LES;                    // fuera de la lesión
    // dentro del nido la matriz es laxa; el máximo está en la banda pericápsula y decae fuera
    const banda=dn<0?0.25:Math.exp(-((Math.max(0,dl)/110)**2));
    const v=clamp(P.stroma*banda+0.04*rng(),0,1);
    S.ecm[k]=v;S.ecm0[k]=v;S.ecmBase[k]=v;
    S.xl[k]=clamp(P.xlink*banda+0.05,0,1);
    S.dnido[k]=dn;                                         // lo reusa la perfusión
    const rad=aNido(x,y), tan=rad+Math.PI/2;
    S.fibA[k]=P.tacs>rng()?rad:tan;
    // anisotropía máxima pegada al borde del nido, que es donde está la cápsula alineada
    S.fibS[k]=clamp(Math.exp(-((Math.max(0,dn)/60)**2))*banda*(0.35+0.65*P.xlink),0,1);
    S.chemo[k]=0;S.cxcl12[k]=0;S.tgf[k]=0;S.ifng[k]=0;S.supp[k]=0;S.stress[k]=0;
  }
  computePerfusion();
  /* ---------- Células tumorales: una población por nido ---------- */
  S.relapse=!!(S.seed&&S.seed.length>=5);
  const nuevaCelula=(x,y)=>{
    let mg,ag,pd,sf,gl;
    if(S.relapse){
      const s0=S.seed[rng()*S.seed.length|0];
      mg=s0.mhcGene&&rng()>0.004;
      ag=s0.ag?rng()>0.004:rng()<0.05;
      pd=clamp(s0.pdl1g+gauss()*0.05,0,1);
      sf=clamp(s0.soft+gauss()*0.05,0,1);gl=clamp(s0.glyco+gauss()*0.05,0,1);
    }else{mg=rng()>P.mhcLoss; ag=rng()<P.antigen; pd=clamp(P.pdl1+gauss()*0.12,0,1);
      sf=clamp(P.soft0+gauss()*0.08,0,1);gl=clamp(P.glyco0+gauss()*0.08,0,1);}
    return newCancer(x,y,mg,ag,pd,sf,gl);
  };
  const DENS=0.0055;            // células por µm², la densidad de empaquetado del nido original
  for(const n of nidos){
    const cuantas=Math.max(6,Math.round(DENS*Math.PI*n.r*n.r));
    for(let i=0;i<cuantas;i++){
      const a=rng()*6.283,r=n.r*Math.sqrt(rng());
      S.cells.push(nuevaCelula(n.x+r*Math.cos(a),n.y+r*Math.sin(a)));
    }
  }
  /* ---------- Epitelio sano: fuera de la lesión ---------- */
  let n=0;while(n<300){
    const x=12+rng()*(W-24),y=12+rng()*(H-24);
    if(Math.hypot(x-cx,y-cy)<LES+45)continue;
    S.cells.push({k:0,x,y,mhcGene:true,mhc:1,ag:false,pdl1:0,pdl1g:0,soft:0.3,glyco:0,
      r:4.5,fx:0,fy:0,press:0,alive:true,dy:0,dmg:0});n++;
  }
  const nt=Math.round(NTREG*P.treg*1.3);
  for(let i=0;i<nt;i++){
    const a=rng()*6.283,r=LES*Math.sqrt(rng());
    S.tregs.push({x:clamp(cx+r*Math.cos(a),5,W-5),y:clamp(cy+r*Math.sin(a),5,H-5),
      h:rng()*6.283});
  }
  if(!S.genomes)S.genomes=Array.from({length:POP},newGenome);
  S.comp0=composition();
  S.deck=null;S.recIn=0;S.recOut=0;
  S.agents=Array.from({length:Math.max(1,P.nSeed)},()=>makeAgent(pickClone()));
  for(let t=0;t<500;t++)updateFields();
}
/** Perfusión = vasos, menos la compresión por estrés sólido. De ahí sale el oxígeno. */
function computePerfusion(){
  for(let jj=0;jj<GY;jj++)for(let ii=0;ii<GX;ii++){
    const x=(ii+.5)*G,y=(jj+.5)*G,k=jj*GX+ii;let o=0;
    for(const v of S.vessels)o=Math.max(o,Math.exp(-(((x-v.x)**2+(y-v.y)**2)/(2*130*130))));
    // estrés sólido comprime la luz vascular: el mecanismo por el que el estroma asfixia al tumor
    const comp=1/(1+2.2*S.stress[k]);
    S.perf[k]=o*comp;
    // El interior del nido consume y está lejos del vaso: la hipoxia es por nido, no un núcleo
    // único en el centro del campo, que es lo que suponía la geometría anterior.
    const dn=S.dnido?S.dnido[k]:1e9;
    S.oxy[k]=clamp(0.18+0.82*S.perf[k]*(dn<0?0.40:1),0,1);
  }
}
function composition(){
  let c=0,loss=0,noag=0,pd=0,pg=0,mhc=0,sf=0,gl=0,pr=0;
  for(const x of S.cells)if(x.alive&&x.k===1){c++;if(!x.mhcGene)loss++;else if(!x.ag)noag++;
    pd+=x.pdl1;pg+=x.pdl1g;mhc+=x.mhc;sf+=x.soft||0;gl+=x.glyco||0;pr+=x.press||0;}
  return {n:c,loss:c?loss/c:0,noag:c?noag/c:0,pdl1:c?pd/c:0,pdl1g:c?pg/c:0,mhc:c?mhc/c:0,
    soft:c?sf/c:0,glyco:c?gl/c:0,press:c?pr/c:0};
}

/* ===================== Campos ===================== */
function diffuse(f,D,decay){
  const t=S.tmp;
  for(let j=0;j<GY;j++)for(let i=0;i<GX;i++){
    const k=j*GX+i,c=f[k];
    const nb=(i>0?f[k-1]:c)+(i<GX-1?f[k+1]:c)+(j>0?f[k-GX]:c)+(j<GY-1?f[k+GX]:c);
    t[k]=(c*(1-D)+nb*D*0.25)*decay;
  }
  f.set(t);
}
function updateFields(){
  for(const c of S.cells)if(c.alive&&c.k===1){
    const k=gi(c.x,c.y);
    // CXCL9/10: emisión basal baja más la inducida por el IFN-γ local de las sinapsis
    S.chemo[k]+=P.chemoBasal+P.chemoIfn*Math.tanh(S.ifng[k]*0.6);
    S.tgf[k]+=0.02*P.tgf;
  }
  for(const f of S.cafs){
    const k=gi(f.x,f.y);
    S.tgf[k]+=0.05*P.tgf*f.my;                      // myCAF: TGF-β y colágeno
    S.cxcl12[k]+=0.35*(1-f.my);                     // iCAF: CXCL12 retentiva (Feig 2013)
    S.ecm0[k]=Math.min(1,S.ecm0[k]+0.0006*P.caf*f.my);
    S.xl[k]=Math.min(1,S.xl[k]+0.00025*P.xlink*f.my);
  }
  for(const t of S.tregs){const k=gi(t.x,t.y);S.supp[k]+=0.5;S.tgf[k]+=0.03*P.tgf;}
  // recambio: la matriz se repone hacia ecm0 y ecm0 decae hacia el basal del preset,
  // de modo que la deposición de los CAFs no acumula de forma monótona
  for(let k=0;k<NG;k++){
    S.ecm[k]+=(S.ecm0[k]-S.ecm[k])*0.0016*(0.3+P.caf);
    S.ecm0[k]+=(S.ecmBase[k]-S.ecm0[k])*0.0004;
  }
  diffuse(S.chemo,0.95,0.996);
  diffuse(S.cxcl12,0.90,0.992);
  diffuse(S.tgf,0.80,0.972);
  diffuse(S.ifng,0.90,0.955);
  diffuse(S.supp,0.70,0.90);
}
/**
 * Mecánica celular por pares, al modo de PhysiCell: repulsión al solaparse y adhesión de
 * corto alcance, integradas con dinámica sobreamortiguada. La presión por célula es la suma
 * de las repulsiones, y es la que inhibe la división por contacto. Sustituye al conteo de
 * vecinos que usaba antes, que no era mecánica sino un recuento arbitrario.
 */
function stepMechanics(dt){
  const KR=0.55,KA=0.12;
  for(const c of S.cells){if(c.alive){c.fx=0;c.fy=0;c.press=0}}
  for(const c of S.cells){
    if(!c.alive)continue;
    const ri=c.r*(1+0.30*(c.glyco||0));          // el glicocálix agranda el radio efectivo
    forNear(c.x,c.y,18,o=>{
      if(o===c||!o.alive)return;
      const dx=o.x-c.x,dy=o.y-c.y,d2=dx*dx+dy*dy;
      if(d2<1e-6||d2>324)return;
      const d=Math.sqrt(d2),rj=o.r*(1+0.30*(o.glyco||0)),Req=ri+rj,Rmax=1.6*Req;
      if(d>Rmax)return;
      const ux=dx/d,uy=dy/d;
      let f=0;
      if(d<Req){                                  // repulsión: las blandas resisten menos
        const soft=0.5*((c.soft||0)+(o.soft||0));
        const q=1-d/Req;
        f-=KR*(1-0.55*soft)*q*q;
        c.press+=KR*q*q;
      }
      const qa=1-d/Rmax;
      f+=KA*qa*qa;                                // adhesión
      c.fx+=f*ux;c.fy+=f*uy;
    });
  }
  for(const c of S.cells){
    if(!c.alive||c.dy)continue;
    /* La matriz no sólo amortigua: resiste hasta un umbral. Con amortiguamiento puro la célula
     * siempre acaba desplazándose, sólo que despacio, y en una ronda larga el nido se expandía
     * hasta fusionarse con sus vecinos: la presión se relajaba sola, nunca llegaba al crítico
     * de inhibición por contacto (medido: p90 de 0.48 contra un crítico de 1.0) y la
     * arquitectura glandular se perdía. Una matriz fibrosa entrecruzada tiene tensión de
     * fluencia: por debajo de ella aguanta, y sólo el exceso de fuerza desplaza a la célula.
     * Eso es lo que mantiene la glándula confinada y hace que la presión se acumule dentro.
     *
     * No bloquea la vía de escape: la célula invasiva se mueve por su propio rumbo guiado por
     * fibra (go-or-grow), no por este término, así que el confinamiento impide la expansión en
     * masa pero no la invasión individual, que es justo la disociación que describe la biología.
     */
    const k=gi(c.x,c.y);
    const dur=S.ecm[k]*(0.5+0.5*S.xl[k]);
    const res=P.ecmYield*dur;                    // fuerza que la matriz resiste sin ceder
    const F=Math.hypot(c.fx,c.fy);
    if(F<=res)continue;
    const exc=(F-res)/F;                         // sólo el excedente produce desplazamiento
    const mov=1/(1+6*dur);
    c.x=clamp(c.x+c.fx*exc*dt*mov,4,W-4);c.y=clamp(c.y+c.fy*exc*dt*mov,4,H-4);
  }
}
/** Estrés sólido: ahora sale de la presión mecánica real, no de un conteo de celularidad. */
/* Cierre continuo para el estrés sólido. El solapamiento por pares no lo produce: a esta
 * densidad las células nunca se atascan, así que la presión de contacto se queda en ~0.09 y
 * nada se comprime. El estrés de una masa en crecimiento confinada depende de cuánto tejido
 * hay por unidad de área y de cuánto resiste la matriz, que es lo que se calcula aquí.
 * 1 corresponde a empaquetamiento denso bajo confinamiento pleno. */
function computeStress(){
  const t=S.tmp;t.fill(0);
  const area=G*G;
  for(const c of S.cells)if(c.alive&&!c.dy){
    const r=c.r*(1+0.30*(c.glyco||0));
    t[gi(c.x,c.y)]+=Math.PI*r*r/area;           // fracción de área ocupada
  }
  // Una celda de rejilla (81 µm²) es más chica que una célula (~109 µm²), así que el valor
  // crudo pasa de 1 y satura. Cuatro pasos de difusión conservativa lo reparten sobre un
  // vecindario de ~9 celdas, que sí es la escala de un empaquetamiento local.
  for(let i=0;i<4;i++)diffuse(t,0.85,1.0);
  for(let k=0;k<NG;k++){
    // Normalizado: 1 corresponde a una región empaquetada y plenamente confinada, de modo
    // que `confine` barre de "sin confinamiento" a "confinamiento total". La ganancia sale
    // de la presión medida en un núcleo empaquetado, no de ajustar un resultado.
    const conf=0.25+0.75*S.ecm[k]*(0.5+0.5*S.xl[k]);
    const pack=clamp((t[k]-0.25)/0.55,0,1);      // por encima de 0.25 empieza a apretar
    S.stress[k]=S.stress[k]*0.9+0.1*P.confine*pack*conf;
  }
  diffuse(S.stress,0.5,0.995);
}
/** Mecanotransducción del CAF: rigidez y TGF-β empujan a myCAF; la cercanía al tumor, a iCAF. */
function stepCAFs(){
  for(const f of S.cafs){
    let nd=1e9,nx=0,ny=0;
    forNear(f.x,f.y,110,c=>{
      if(!c.alive||c.k!==1)return;
      const d=(c.x-f.x)**2+(c.y-f.y)**2;
      if(d<nd){nd=d;nx=c.x;ny=c.y}
    });
    let vx=0,vy=0,dist=1e9;
    if(nd<1e9){
      dist=Math.sqrt(nd);const ux=(nx-f.x)/(dist||1),uy=(ny-f.y)/(dist||1);
      const pull=dist<22?-1:(dist<85?1:0.3);
      vx=ux*pull;vy=uy*pull;
    }else{vx=gauss()*0.3;vy=gauss()*0.3}
    f.x=clamp(f.x+vx*0.06,4,W-4);f.y=clamp(f.y+vy*0.06,4,H-4);
    const k=gi(f.x,f.y);
    // rigidez (YAP) y TGF-β → myCAF; proximidad al tumor (IL-1) → iCAF
    const toMy=0.004*(clamp(stiffness(k)/8,0,1)+tgfAt(f.x,f.y));
    const toI =0.004*(P.icaf*1.6)*(dist<45?1:0.25);
    f.my=clamp(f.my+toMy-toI,0,1);
    if(f.my>0.5)S.ecm0[k]=Math.min(1,S.ecm0[k]+0.0016*P.caf*f.my);
  }
}
/* ===================== Reconocimiento y paso del linfocito ===================== */
function recog(a,c){
  // El TCR solo ve péptido sobre MHC-I; el NKR solo ve su ausencia. PD-1 bajo no da licencia
  // para matar sin antígeno: baja el umbral de activación del TCR y abre cross-reactividad
  // de baja avidez contra péptidos propios, que también requiere MHC-I.
  let r=a.auto*a.g.tcr*c.mhc;
  if(c.k===1){
    r+=a.g.tcr*c.mhc*(c.ag?1:0.10);                 // TCR: péptido sobre MHC-I
    r+=(1-a.g.tcr)*(Math.max(0,0.95-c.mhc)          // NKR: falta de lo propio
                   +0.14);                          // ligandos de estrés tipo NKG2D
  }
  return r>1?1:r;
}
const inp=new Float32Array(NIN),hid=new Float32Array(NH);
function think(a){
  const w=a.g.w;let k=0;
  for(let i=0;i<NREC;i++)inp[NSENS+i]=P.recur?a.ctx[i]:0;   // sin recurrencia: no recuerda nada
  for(let h=0;h<NH;h++){let s=0;for(let i=0;i<NIN;i++)s+=w[k++]*inp[i];hid[h]=Math.tanh(s);}
  for(let o=0;o<NOUT;o++){let s=w[k++];for(let h=0;h<NH;h++)s+=w[k++]*hid[h];a.out[o]=Math.tanh(s);}
  for(let i=0;i<NREC;i++)a.ctx[i]=hid[i];                 // y lo que recordará en el siguiente
}
function stepAgent(a){
  if(a.dead)return;
  a.aliveTicks++;
  if(P.lifeH>0&&rng()<TICK_S/(3600*P.lifeH)){matarAgente(a);return}
  const ch=Math.cos(a.h),sh=Math.sin(a.h),L=14,kH=gi(a.x,a.y);
  const cF=chemoAt(a.x+ch*L,a.y+sh*L),cB=chemoAt(a.x-ch*L,a.y-sh*L);
  const cL=chemoAt(a.x+sh*L,a.y-ch*L),cR=chemoAt(a.x-sh*L,a.y+ch*L);
  const xF=cxclAt(a.x+ch*L,a.y+sh*L),xB=cxclAt(a.x-ch*L,a.y-sh*L);
  const ecmH=S.ecm[kH],tgH=tgfAt(a.x,a.y),oxH=S.oxy[kH],spH=Math.tanh(S.supp[kH]*0.4);
  // física local: ¿cabe por aquí?
  const A=poreArea(ecmH,S.xl[kH],a.g.mmp), gate=poreGate(A,a.g.squeeze);
  // guía por contacto: alineación entre el rumbo y la fibra local
  const fA=S.fibA[kH],fS=S.fibS[kH];
  const align=Math.cos(2*(a.h-fA));          // +1 paralelo a la fibra, −1 perpendicular
  inp[0]=Math.tanh(4*(Math.log1p(cF)-Math.log1p(cB)));
  inp[1]=Math.tanh(4*(Math.log1p(cL)-Math.log1p(cR)));
  inp[2]=Math.tanh(chemoAt(a.x,a.y)*0.02);
  inp[3]=ecmH;inp[4]=S.ecm[gi(a.x+ch*18,a.y+sh*18)];
  inp[5]=tgH;inp[6]=oxH;inp[7]=spH;
  let best=null,bs=0,bd=0,br=0;
  forNear(a.x,a.y,RSCAN,c=>{
    if(!c.alive||c.dy)return;
    const dx=c.x-a.x,dy=c.y-a.y,d=Math.sqrt(dx*dx+dy*dy);if(d>RSCAN)return;
    const r=recog(a,c);if(r<0.05)return;
    const sc=r/(1+d/10);if(sc>bs){bs=sc;best=c;bd=d;br=r;}
  });
  if(best){const g=Math.atan2(best.y-a.y,best.x-a.x)-a.h;inp[8]=Math.sin(g);inp[9]=Math.cos(g);inp[10]=bd/RSCAN;inp[11]=br;}
  else{inp[8]=0;inp[9]=0;inp[10]=1;inp[11]=0;}
  inp[12]=a.e;inp[13]=a.ex;inp[14]=a.eng>0?1:0;inp[15]=a.g.tcr;inp[16]=1;
  inp[17]=Math.tanh(4*(Math.log1p(xF)-Math.log1p(xB)));   // gradiente de CXCL12
  inp[18]=Math.tanh(cxclAt(a.x,a.y)*0.05);                // nivel de CXCL12
  inp[19]=gate;                                           // ¿pasa el poro?
  inp[20]=align*fS;                                       // fibra local
  let turn,thr,syn,deg,push;
  if(P.policy){
    think(a);
    turn=a.out[0];thr=(a.out[1]+1)/2;syn=a.out[2]>0;deg=a.out[3]>0;push=(a.out[4]+1)/2;
  }else{
    // Control nulo: caminata persistente con sesgo quimiotáctico (Sadjadi 2020), sin red.
    // Su ganancia y su persistencia evolucionan igual que los demás genes, de modo que
    // la comparación es entre dos políticas optimizadas, no contra una mal parametrizada.
    const touching=a.refr<=0&&!!best&&bd<11+4*(best.glyco||0);
    // El giro lo dirige el gradiente LATERAL (inp[1]); el frente-atrás (inp[0]) modula la
    // persistencia, como en una caminata sesgada clásica.
    const cg=1-P.guideChemo*ecmH;                  // la matriz apaga la guía química
    turn=clamp(-inp[1]*(0.5+4.0*a.g.kchemo)*cg,-1,1)
        +gauss()*(0.9-0.8*a.g.persist)*(1-0.5*Math.max(0,inp[0])*cg);
    // Arresto al contacto: el linfocito real se detiene al reconocer antígeno. Sin esto el
    // control nulo no puede sostener la sinapsis y la comparación quedaría amañada.
    thr=touching?0.05:0.9;syn=touching;deg=ecmH>0.45;push=ecmH>0.45?1:0;
  }
  if(a.refr>0){a.refr--;syn=false;}
  /* Atrapamiento por macrófagos perivasculares (Peranzoni 2018, PNAS 115:E4041). En el estroma
   * de carcinoma humano los macrófagos retienen a las CD8 con interacciones de larga duración;
   * depletarlos restaura la migración y la entrada a los nidos, aunque no erradica el tumor.
   * Mientras dura la retención el linfocito no avanza, pero sigue gastando y agotándose. */
  if(a.held>0){a.held--;thr=0.03;syn=false;}
  else if(P.macro>0&&S.macs.length){
    for(const mm of S.macs){
      if(Math.abs(mm.x-a.x)>16||Math.abs(mm.y-a.y)>16)continue;
      if(Math.hypot(mm.x-a.x,mm.y-a.y)<16&&rng()<P.macroCapt){
        a.held=Math.round(P.macroMin*60/TICK_S);thr=0.03;syn=false;break;
      }
    }
  }
  const supp=clamp(0.55*spH+0.45*tgH,0,1);
  // retención por CXCL12: el linfocito se queda pegado al estroma (Feig 2013)
  const retain=P.cxcr4block?0:clamp(Math.tanh(cxclAt(a.x,a.y)*0.05)*a.g.cxcr4,0,0.9);
  a.h+=turn*0.33;
  // guía por contacto: la fibra tuerce el rumbo hacia su eje
  if(fS>0.05){
    let d1=((fA-a.h+Math.PI*2.5)%Math.PI)-Math.PI/2;
    a.h+=d1*0.25*fS;
  }
  // velocidad: curva medida v(ρ) × puerta estérica × alineación × agotamiento × retención
  const sp=vFree(ecmH)*thr*gate*(1-0.55*a.ex)*(1-0.25*supp)*(1-retain);
  // Movilidad anisotrópica. En matriz alineada el desplazamiento a lo largo de la fibra es
  // libre y el transversal queda casi bloqueado: ésa es la exclusión que describe Salmon 2012,
  // trayectorias que siguen la cápsula sin poder entrar al nido. Antes la guía era un
  // multiplicador débil de la rapidez y la quimiotaxis la dominaba sin dificultad.
  let dx=Math.cos(a.h)*sp,dy=Math.sin(a.h)*sp;
  if(fS>0.02){
    const cf=Math.cos(fA),sf=Math.sin(fA);
    const along=dx*cf+dy*sf, across=(-dx*sf+dy*cf)*(1-0.92*fS);
    dx=along*cf-across*sf;dy=along*sf+across*cf;
  }
  /* Membrana basal periglandular. Es el borde de la glándula, no el grosor del estroma.
   *
   * Hacía falta porque en 67 réplicas que barrieron anchura del estroma (20–180 µm), vida del
   * efector, reclutamiento y macrófagos, la fracción de linfocitos que cruzaba el estroma y
   * tocaba una célula tumoral nunca bajó de 0.71 y tuvo mediana 0.986: el estroma no era
   * barrera en ninguna condición. Ensanchar la banda no excluía a nadie porque el linfocito la
   * atravesaba igual; lo que no había era nada que le costara ENTRAR al nido.
   *
   * La estructura que falta es la que la histología sí tiene: las glándulas del PDAC están
   * rodeadas de membrana basal, y cruzarla pide proteólisis. Esto además reconcilia a Carstens
   * 2017, que no encontró correlación entre densidad de colágeno-I o aSMA y escasez de células
   * T: si la barrera estuviera en el grueso del estroma, esa correlación debería existir; si
   * está en el borde de la glándula, no tiene por qué.
   *
   * El cruce se juega sólo al entrar, no al salir, y lo abre la proteólisis del propio
   * linfocito (su gen mmp), que es la vía por la que la evolución puede aprender a entrar.
   */
  if(P.bm>0&&S.sd){
    const dIn=S.sd[gi(a.x,a.y)], dOut=S.sd[gi(clamp(a.x+dx,4,W-4),clamp(a.y+dy,4,H-4))];
    if(dIn>0&&dOut<=0){
      const paso=(1-P.bm)+P.bm*a.g.mmp;           // mmp=1 cruza como si no hubiera membrana
      if(rng()>paso){dx=0;dy=0;a.h+=Math.PI*(0.5+rng());}  // rebota en el borde
    }
  }
  a.x+=dx;a.y+=dy;
  if(a.x<4||a.x>W-4){a.x=clamp(a.x,4,W-4);a.h=Math.PI-a.h}
  if(a.y<4||a.y>H-4){a.y=clamp(a.y,4,H-4);a.h=-a.h}
  // costos: moverse, proteólisis, IFN-γ, y deformar el núcleo para cruzar poros estrechos
  // Vida media del efector del orden de un par de días, no de una ronda: antes el gasto
  // mataba a toda la población en cada ronda y volvía inmedible el observable espacial.
  a.e-=(0.00009+0.00022*thr+0.00014*a.g.mmp+0.00012*a.g.ifng
     +0.00060*a.g.squeeze*(1-gate)*thr)*P.burn;
  if(deg&&push>0.3){
    const k2=gi(a.x+ch*G,a.y+sh*G);
    S.ecm[kH]=Math.max(0,S.ecm[kH]-0.030*a.g.mmp*push);
    S.ecm[k2]=Math.max(0,S.ecm[k2]-0.030*a.g.mmp*push);
    S.xl[kH]=Math.max(0,S.xl[kH]-0.004*a.g.mmp*push);
    a.e-=0.0011*a.g.mmp*push*P.burn;
  }
  const reach=11+4*(best?(best.glyco||0):0);   // el glicocálix aleja el punto de contacto
  if(syn&&best&&bd<reach){
    a.eng++;a.tgt=best;a.e-=0.0013*P.burn;a.fail++;
    if(best.k===1&&a.tFirst===null){a.tFirst=S.T||0;
      if(a.rec&&a.rec.tc===null){a.rec.tc=a.tFirst;
        a.rec.desp=Math.hypot(a.x-a.rec.x0,a.y-a.rec.y0);}}
    S.ifng[kH]+=0.30*a.g.ifng*(best.k===1?1:0.3);
    if(best.k===1)a.ex=Math.min(1,a.ex+0.018*best.pdl1*a.g.pd1*(1-P.pd1block)*(1+tgH)*(1-0.6*a.mem));
    // Citotoxicidad aditiva (Weigelin 2021): golpes subletales que se acumulan y se reparan.
    // La rigidez del sustrato favorece la mecanotransducción del TCR en la sinapsis.
    const mech=0.85+0.3*clamp(stiffness(kH)/10,0,1);
    // Mecánica del blanco: las células con menos actomiosina cortical resisten la lisis
    // (Tello-Lafoz 2021) y un glicocálix grueso estorba la sinapsis (mecánica del glicocálix).
    const soft=best.soft||0, glyco=best.glyco||0;
    const target=(1-0.55*soft)/(1+2.2*glyco);
    const pHit=P.immunity*0.10*br*(1-0.70*supp)*(1-0.85*a.ex)*(0.45+0.55*S.oxy[kH])*mech*target
             *Math.min(1,a.eng/(4-2.5*a.mem));
    if(rng()<pHit){
      best.dmg+=1;a.hits++;a.fail=0;
      if(best.dmg>=DMG_HITS){
        best.dy=1;
        if(best.k===1){a.kills++;a.e=Math.min(1,a.e+0.10);
          a.ks_n++;a.ks_ag+=best.ag?1:0;a.ks_mhc+=best.mhc;}
        else a.hk++;
        /* Rearme tras la lisis. Antes el linfocito soltaba el enganche pero conservaba el
         * blanco y podía volver a engancharse en el paso siguiente; dentro de un nido denso
         * siempre hay un vecino, así que quedaba clavado ahí indefinidamente. Medido: el 76%
         * de los linfocitos del tejido estaba en sinapsis en cualquier instante, y el nido
         * funcionaba como estado absorbente. Eso explica por qué ni la anchura del estroma, ni
         * la membrana basal, ni quitar el gradiente de quimiocina, ni soltar las sinapsis
         * improductivas movían la distribución: el destino absorbía en todos los casos.
         *
         * Recargar gránulos lleva tiempo real, así que el rearme no es un parche: durante él
         * el linfocito no puede matar y se mueve, que es como sale del nido. */
        a.eng=0;
        if(P.rearmMin>0){
          a.tgt=null;a.fail=0;
          a.refr=Math.max(a.refr,Math.round(P.rearmMin*60/TICK_S));
          a.h+=Math.PI*(0.5+rng());
        }
      }
    }
  }else{a.eng=Math.max(0,a.eng-1);a.tgt=null;a.fail=0}
  // sinapsis larga sin golpe lítico: se suelta, da la vuelta y no se detiene por un rato
  if(P.dwellMin>0&&a.fail>P.dwellMin*60/TICK_S){
    a.fail=0;a.eng=0;a.tgt=null;a.h+=Math.PI*(0.5+rng());
    a.refr=Math.round(P.refractMin*60/TICK_S);
  }
  /* Agotamiento crónico por residencia en el tejido, y egreso.
   *
   * Hasta aquí el agotamiento sólo ocurría en la sinapsis, contra PD-L1: un linfocito que
   * vagaba por el estroma sin tocar nunca una célula tumoral llegaba al nido tan competente
   * como al entrar. En PDAC humano ocurre lo contrario —los CD8 del estroma son en buena parte
   * disfuncionales— y esa diferencia importa porque el modelo mide DÓNDE están los linfocitos
   * cuando lo que distingue un tumor excluido es dónde están los FUNCIONALES.
   *
   * Acoplarlo al TGF-β y a la hipoxia locales lo acopla al tránsito sin inventar un mecanismo
   * nuevo: el que tarda en cruzar acumula exposición y llega agotado, el que cruza rápido llega
   * entero. Es la hipótesis de estado estacionario escrita sobre la función y no sobre la
   * posición, y se puede falsar: si es cierta, la exclusión funcional debe aparecer sin que
   * haga falta ninguna barrera que impida el paso.
   */
  if(P.exChronic>0){
    const kE=gi(a.x,a.y);
    a.ex=Math.min(1,a.ex+P.exChronic*(0.30+0.70*S.tgf[kE])*(1-0.45*S.oxy[kE])*(1-0.5*a.mem));
  }
  if(P.feed>0)a.e=Math.min(1,a.e+P.feed*(0.25+0.75*S.oxy[gi(a.x,a.y)]));
  a.ex=Math.max(0,a.ex-0.00035);
  /* Egreso: el efector que no encuentra blanco se va del tejido, no sólo se muere. Sin esta
   * salida, `lifeH` tenía que hacer de las dos cosas y la única forma de ajustar la densidad
   * humana era una vida de 3 h, implausible para un linfocito en tejido. Con egreso, `lifeH`
   * vuelve a significar vida y la residencia la fija este término. No se van los que están en
   * sinapsis: el que encontró a quién matar se queda. */
  if(P.egress>0&&!a.eng&&!a.held&&rng()<P.egress){
    if(a.rec&&a.rec.tEnd===null)a.rec.salida="egreso";
    matarAgente(a);S.egresos=(S.egresos||0)+1;return;
  }
  if(a.e<=0)matarAgente(a);
}
function stepTregs(){
  for(const t of S.tregs){
    const ch=Math.cos(t.h),sh=Math.sin(t.h),L=14;
    const d=Math.log1p(chemoAt(t.x+ch*L,t.y+sh*L))-Math.log1p(chemoAt(t.x-ch*L,t.y-sh*L));
    t.h+=clamp(d*2.5,-0.3,0.3)+gauss()*0.12;
    const sp=0.9*(1-0.8*S.ecm[gi(t.x,t.y)]);
    t.x=clamp(t.x+Math.cos(t.h)*sp,5,W-5);t.y=clamp(t.y+Math.sin(t.h)*sp,5,H-5);
  }
}
function stepTumor(){
  let n=0;for(const c of S.cells)if(c.alive&&c.k===1&&!c.dy)n++;
  const born=[];
  // tasa de división a partir del tiempo de duplicación declarado, con aceleración explícita
  const pDiv=Math.log(2)/(Math.max(1,P.doublingH)*3600/TICK_S)*P.accel;
  const dmgDecay=Math.pow(0.5,TICK_S/60/DMG_HALF);     // reparación del daño subletal
  const cx=W/2,cy=H/2;
  for(const c of S.cells){
    if(!c.alive)continue;
    if(c.dy){if(++c.dy>60){c.alive=false;S.fade.push({x:c.x,y:c.y,t:18})}continue}
    c.dmg*=dmgDecay;
    if(c.k!==1)continue;
    // Crece hasta el tamaño de división. Sin este crecimiento las hijas nacían ya en su
    // distancia de equilibrio, no había solapamiento y la presión de crecimiento era nula.
    if(c.r<R_DIV)c.r=Math.min(R_DIV,c.r+R_GROW);
    const k=gi(c.x,c.y),ifn=Math.tanh(S.ifng[k]*0.6);
    if(c.mhcGene)c.mhc=clamp(c.mhc+((MHC0+(1-MHC0)*ifn)-c.mhc)*0.012,0,1);
    c.pdl1=clamp(c.pdl1+((c.pdl1g+(1-c.pdl1g)*ifn)-c.pdl1)*0.012,0,1);
    // El estroma restringe: el estrés sólido frena la división (Rhim y Özdemir 2014).
    const restrain=1/(1+2.5*S.stress[k]);
    const agGain=0.0015+0.0055*P.antigen;
    // Inhibición por contacto mecánica: la célula deja de dividirse por encima de una presión
    // umbral. Las blandas se comprimen más, así que alcanzan ese umbral antes.
    const pCrit=P.pressCrit*(1-0.40*c.soft);
    if(c.r<R_DIV-1e-9)continue;              // no se divide antes de alcanzar su tamaño
    if(!(P.goOrGrow&&c.inv)&&c.press<pCrit&&rng()<pDiv*(1-n/P.cap)*(0.35+0.65*S.oxy[k])*restrain){
      /* La hija necesita sitio, y el sitio lo concede la matriz. Antes se colocaba a 6 µm en
       * un ángulo cualquiera sin consultar al estroma, así que la glándula se expandía
       * dividiéndose hacia afuera por mucho colágeno que hubiera: la fuga no era mecánica sino
       * mitótica, y ningún término de confinamiento podía detenerla. Se prueban unas pocas
       * direcciones y se acepta la primera donde la matriz ceda; si ninguna cede, la célula no
       * se divide y queda empaquetada, que es como se acumula la presión que luego dispara la
       * inhibición por contacto. La vía de escape sigue abierta por invasión individual. */
      let a=0,sitio=false;
      for(let t=0;t<4&&!sitio;t++){
        a=rng()*6.283;
        const kd=gi(clamp(c.x+6*Math.cos(a),5,W-5),clamp(c.y+6*Math.sin(a),5,H-5));
        sitio=S.ecm[kd]*(0.5+0.5*S.xl[kd])<P.ecmBlock;
      }
      if(!sitio)continue;
      c.r=4.2;                                   // la madre vuelve a tamaño post-mitótico
      born.push(newCancer(clamp(c.x+6*Math.cos(a),5,W-5),clamp(c.y+6*Math.sin(a),5,H-5),
        c.mhcGene&&rng()>0.0045,
        c.ag?rng()>P.agLoss:rng()<agGain,
        clamp(c.pdl1g+gauss()*0.03,0,1),
        clamp(c.soft+gauss()*0.035,0,1),            // los rasgos mecánicos también mutan
        clamp(c.glyco+gauss()*0.035,0,1)));
      n++;
    }
    // Invasión y diseminación. El confinamiento mecánico la reprime: al perder estrés sólido
    // la célula se suelta y migra guiada por las fibras. Por eso degradar el estroma mejora el
    // acceso del linfocito y a la vez abre la vía de escape, que es la lección de Rhim y
    // Özdemir 2014 y del fracaso de HALO-301.
    // La propensión invasiva crece al soltarse el confinamiento por colágeno
    // (Chen y Kalluri 2021: deletar colágeno I en myCAF acelera el PDAC) y con la hipoxia.
    if(!c.inv&&rng()<P.invRate*(1-S.ecm[k])*(1+1.5*(1-S.oxy[k]))*(0.4+1.6*c.soft))c.inv=1;
    if(c.inv&&P.goOrGrow&&rng()<P.metRate){c.inv=0;c.ih=undefined;}   // reversión epitelial
    if(c.inv){
      if(c.ih===undefined)c.ih=S.fibA[k]+(rng()<0.5?0:Math.PI);
      c.ih+=0.12*S.fibS[k]*Math.sin(S.fibA[k]-c.ih)+gauss()*0.09;  // guía por fibra, pesada por anisotropía
      c.x=clamp(c.x+Math.cos(c.ih)*0.35,5,W-5);c.y=clamp(c.y+Math.sin(c.ih)*0.35,5,H-5);
      // sale del campo de la lesión: se cuenta como diseminada
      if(Math.hypot(c.x-cx,c.y-cy)>P.lesionUm+140){c.alive=false;S.disseminated++;}
    }
  }
  for(const b of born)S.cells.push(b);
}
function step(){
  for(const b of S.bk)b.length=0;
  for(const c of S.cells)if(c.alive)S.bk[bidx(c.x,c.y)].push(c);
  updateFields();
  for(const a of S.agents)stepAgent(a);
  recruitAgents();
  stepMechanics(2.0);
  if(S.tick%4===0)stepCAFs();
  if(S.tick%10===0){computeStress();computePerfusion();}
  stepTregs();stepTumor();
  for(let i=S.fade.length-1;i>=0;i--)if(--S.fade[i].t<=0)S.fade.splice(i,1);
  S.tick++;S.T=(S.T||0)+1;
  // Instantánea espacial a media ronda: es lo que se compara con imagen multiplex, y al
  // cierre de la ronda ya no hay con qué medirla.
  if(S.tick===Math.floor(P.genTicks*0.5))S.snapshot=spatialSnapshot();
  if(S.tick%60===0)S.cells=S.cells.filter(c=>c.alive);
  let can=0;for(const c of S.cells)if(c.alive&&c.k===1)can++;
  const alive=S.agents.some(a=>!a.dead);
  if(S.tick>=P.genTicks||can===0||!alive){endGeneration(can===0);return true}
  return false;
}

/**
 * Extravasación de nuevos efectores desde los vasos. El repertorio circulante es S.genomes;
 * de ahí se toma el clon que llega. Los vasos comprimidos reclutan menos, que es la vía por
 * la que el estrés sólido del estroma excluye inmunidad sin tocar la migración.
 */
/* Un vaso que el tumor alcanza al crecer queda cooptado: rodeado de células tumorales y de
 * VEGF, su endotelio se vuelve anérgico como el de un vaso intratumoral de origen. Se
 * reevalúa cada 60 pasos (20 min) con la máscara tumoral de los compartimentos de imagen. */
const COOPT_EVERY=60;
function updateCooption(){
  const sd=tumorDistanceField();S.sd=sd;
  for(const v of S.vessels)v.coopt=sd[gi(v.x,v.y)]<=P.cooptUm;
}
function recruitAgents(){
  if(S.tick%COOPT_EVERY===0)updateCooption();
  let vivos=0;for(const a of S.agents)if(!a.dead)vivos++;
  if(vivos>=P.maxAgents||!S.genomes)return;
  for(const v of S.vessels){
    const k=gi(v.x,v.y);
    /* La quimiocina hacía doble trabajo: dirigía al linfocito hacia el nido Y controlaba su
     * extravasación. Eso impide probar la hipótesis del tumor frío, porque bajar CXCL9/10 para
     * quitar el gradiente que llama al nido vaciaba también el tejido (con chemoBasal=0 el
     * campo quedaba en 5.5 linfocitos y no había a quién excluir). Son dos pasos distintos:
     * la extravasación depende sobre todo de adhesión endotelial, y existe un tráfico basal
     * que no necesita CXCL9/10. `recruitFloor` es esa fracción independiente de quimiocina. */
    const quim0=Math.tanh(S.chemo[k]*0.02);
    const quim=P.recruitFloor+(1-P.recruitFloor)*quim0;
    const ifn=Math.tanh(S.ifng[k]*0.5);
    const dentro=v.intra||v.coopt;
    const adh=(1+1.2*ifn)*(dentro?1-P.anergy*(1-ifn):1);   // IFN-γ activa el endotelio
    if(rng()<P.recruit*S.perf[k]*quim*adh){
      S.agents.push(makeAgent(pickClone(),v));
      if(dentro)S.recIn=(S.recIn||0)+1;else S.recOut=(S.recOut||0)+1;
      if(++vivos>=P.maxAgents)return;
    }
  }
}

/**
 * Distancia con signo de cada celda de rejilla al borde del tumor, en µm (negativa dentro).
 * La máscara es el tumor vivo tras un cierre morfológico de una celda, para que los huecos
 * entre células no cuenten como estroma. Chamfer 3-4 en dos pasadas.
 */
function tumorDistanceField(){
  // Ocupación: fracción de área cubierta por células tumorales, suavizada en 3×3 celdas
  // (27 µm). El compartimento tumoral es donde esa fracción pasa de 0.25: una célula
  // invasiva aislada en el estroma no lo convierte en tumor, igual que en la patología.
  const occ=new Float32Array(NG),m=new Uint8Array(NG),t=new Uint8Array(NG);
  for(const c of S.cells)if(c.alive&&c.k===1&&!c.dy)occ[gi(c.x,c.y)]+=Math.PI*c.r*c.r/(G*G);
  for(let j=0;j<GY;j++)for(let i=0;i<GX;i++){
    let s=0,n=0;
    for(let dj=-1;dj<=1;dj++)for(let di=-1;di<=1;di++){
      const ii=i+di,jj=j+dj;if(ii<0||jj<0||ii>=GX||jj>=GY)continue;s+=occ[jj*GX+ii];n++;}
    m[j*GX+i]=s/n>=0.25?1:0;
  }
  const morph=(src,dst,val)=>{          // val=1 dilata, val=0 erosiona
    for(let j=0;j<GY;j++)for(let i=0;i<GX;i++){
      let r=src[j*GX+i];
      for(let dj=-1;dj<=1&&r!==val;dj++)for(let di=-1;di<=1;di++){
        const ii=i+di,jj=j+dj;if(ii<0||jj<0||ii>=GX||jj>=GY)continue;
        if(src[jj*GX+ii]===val){r=val;break}
      }
      dst[j*GX+i]=r;
    }
  };
  morph(m,t,1);morph(t,m,0);
  const chamfer=inside=>{                 // distancia a la celda más cercana del otro lado
    const d=new Float32Array(NG);
    for(let k=0;k<NG;k++)d[k]=(m[k]===1)===inside?1e9:0;
    const pass=(j0,j1,dj,i0,i1,di)=>{
      for(let j=j0;j!==j1;j+=dj)for(let i=i0;i!==i1;i+=di){
        const k=j*GX+i;if(d[k]===0)continue;
        const nb=[[-di,0,3],[0,-dj,3],[-di,-dj,4],[di,-dj,4]];
        for(const [a,b,w] of nb){const ii=i+a,jj=j+b;
          if(ii<0||jj<0||ii>=GX||jj>=GY)continue;
          const v=d[jj*GX+ii]+w;if(v<d[k])d[k]=v;}
      }
    };
    pass(0,GY,1,0,GX,1);pass(GY-1,-1,-1,GX-1,-1,-1);
    for(let k=0;k<NG;k++)d[k]*=G/3;
    return d;
  };
  const out=chamfer(false),inn=chamfer(true),sd=new Float32Array(NG);
  let any=false;for(let k=0;k<NG;k++)if(m[k]){any=true;break}
  for(let k=0;k<NG;k++)sd[k]=!any?1e9:(m[k]?-inn[k]:out[k]);
  return sd;
}
/* Compartimentos de la imagen multiplex: tumor, margen invasor (0–50 µm fuera del borde) y
 * estroma (50–150 µm). La densidad por compartimento y su cociente distinguen el fenotipo
 * inflamado (tumor ≳ margen), excluido (margen ≫ tumor) y desierto (ambos bajos). */
const MARGIN_UM=50,STROMA_UM=150;
/* Umbral de proximidad de Carstens 2017 (Nat Commun 8:15095, mIF sobre TMA de 96 pacientes):
 * lo que correlacionó con supervivencia no fue la densidad total de CD8 sino su proximidad a
 * menos de 20 µm de células tumorales CK8+. Es el observable de validación más exigente que da
 * la literatura humana, porque no se satisface subiendo la densidad global. */
const PROX_UM=20;
/** Distancias de cada linfocito vivo al tumor más cercano, fracción en el nido y densidad por compartimento. */
function spatialSnapshot(){
  const dists=[];let inNest=0,liveA=0,prox20=0,funcs=0;
  const porOrigen={periferico:[0,0],intratumoral:[0,0],residente:[0,0]};  // [vivos, en nido]
  const sd=tumorDistanceField();
  const area=[0,0,0],cnt=[0,0,0],fun=[0,0,0];   // fun: sólo los que siguen siendo funcionales
  const region=d=>d<=0?0:d<=MARGIN_UM?1:d<=STROMA_UM?2:-1;
  for(let k=0;k<NG;k++){const r=region(sd[k]);if(r>=0)area[r]+=G*G/1e6;}
  for(const a of S.agents){
    if(a.dead)continue;liveA++;
    // "En el nido" es estar dentro de la máscara tumoral, no dentro de un círculo centrado en
    // el campo: con nidos múltiples el criterio geométrico anterior no significaba nada.
    const dentro=sd[gi(a.x,a.y)]<=0;
    const o=porOrigen[a.origen||"periferico"];o[0]++;
    if(dentro)o[1]++;
    let nd=1e9;
    for(const c of S.cells)if(c.alive&&c.k===1&&!c.dy){
      const d=(c.x-a.x)**2+(c.y-a.y)**2;if(d<nd)nd=d;
    }
    if(nd<1e9){const dd=Math.sqrt(nd);dists.push(dd);if(dd<=PROX_UM)prox20++;}
    if(dentro)inNest++;
    // Funcional = agotamiento por debajo del umbral. Es el equivalente del corte de
    // positividad de PD-1/TOX en un multiplex: el linfocito sigue ahí y se cuenta en la
    // densidad total, pero ya no cuenta como efector competente.
    const vivo=a.ex<P.exFunc;
    if(vivo)funcs++;
    const r=region(sd[gi(a.x,a.y)]);
    if(r>=0){cnt[r]++;if(vivo)fun[r]++;}
  }
  const dens=area.map((A,r)=>A>0?cnt[r]/A:null);
  const densF=area.map((A,r)=>A>0?fun[r]/A:null);
  return {dists,inNest,liveA,porOrigen,dens,densF,area,cnt,fun,prox20,funcs};
}

/* ===================== Selección ===================== */
/* La aptitud premia lisis y castiga daño al epitelio sano. El término de cercanía que
 * tenía antes premiaba acercarse en vez de matar, y la política lo explotaba. */
/* Por tasa, no por total: con reclutamiento continuo los clones que llegan tarde tienen
 * menos tiempo, y compararlos por total los castigaría por el momento de su llegada.
 * El denominador se acota para que un recluta de vida muy corta no amplifique el ruido. */
const fitness=a=>(a.kills-P.wHealthy*a.hk)
  *P.genTicks/Math.max(a.aliveTicks,0.25*P.genTicks);
/**
 * Lo que se hereda es el clon, no la célula: un clon puede tener muchas células en el tejido.
 * Se suman lisis, daño al sano y tiempo vivido de todas sus células en la ronda. La aptitud
 * es la tasa de lisis neta del clon por célula-ronda vivida, con el mismo piso que la de agente.
 */
function cloneStats(){
  const st=new Map();
  for(const a of S.agents){
    let r=st.get(a.g);
    if(!r){r={g:a.g,K:0,hk:0,ticks:0,cells:0,ks_n:0,ks_ag:0,ks_mhc:0};st.set(a.g,r)}
    r.K+=a.kills;r.hk+=a.hk;r.ticks+=a.aliveTicks;r.cells++;
    r.ks_n+=a.ks_n;r.ks_ag+=a.ks_ag;r.ks_mhc+=a.ks_mhc;
  }
  for(const r of st.values())
    r.f=(r.K-P.wHealthy*r.hk)*P.genTicks/Math.max(r.ticks,0.25*P.genTicks);
  return st;
}
function tour(r){let b=null;for(let i=0;i<3;i++){const c=r[rng()*r.length|0];if(!b||c.f>b.f)b=c}return b.g}
function breed(p1,p2){
  const c=cloneG(p1);
  for(let i=0;i<NW;i++){if(rng()<0.5)c.w[i]=p2.w[i];if(rng()<0.08)c.w[i]+=gauss()*0.35}
  for(const t of GENES){if(rng()<0.5)c[t]=p2[t];c[t]=clamp(c[t]+gauss()*0.04,0,1)}
  c.n=1/POP;
  return c;
}
/** Algoritmo genético con élite y torneo sobre clones evaluados (modo clonal=0). */
function nextGenerationGA(ranked){
  const evald=ranked.filter(r=>r.cells>0);
  const next=[];
  // élite sin repetidos: ranked ya es por clon, así que cada entrada es un genoma distinto
  for(let i=0;i<Math.min(ELITE,evald.length);i++)next.push(cloneG(evald[i].g));
  if(P.memory){
    for(const m of S.memory.slice(0,NMEM)){
      const g=cloneG(m.g);g.mem=m;next.push(g);
    }
  }
  while(next.length<POP)next.push(breed(tour(evald),tour(evald)));
  for(const g of next)g.n=1/POP;
  return next;
}
/**
 * Expansión y contracción clonal (modo clonal=1). Cada lisis de las células de un clon le
 * añade frecuencia; sin estímulo el clon efector se contrae y el de memoria apenas; la
 * tolerancia periférica elimina en proporción al daño al epitelio sano. El repertorio total
 * se renormaliza (nicho homeostático). Los clones más pequeños sin memoria ceden su lugar a
 * subclones de los que se expandieron y a clones naíf nuevos.
 */
function nextGenerationClonal(st){
  const gs=S.genomes;
  for(const g of gs){
    const r=st.get(g)||{K:0,hk:0};
    g.n*=1-(g.mem?P.memContract:P.contract);
    g.n+=P.expand*r.K;
    g.n*=Math.exp(-0.1*P.wHealthy*r.hk);
    g.lastK=r.K;
  }
  // memoria: los clones que de verdad lisaron adquieren (o refrescan) memoria con la
  // especificidad de lo que encontraron; se desgasta un 7% por ronda
  for(const g of gs)if(g.mem){g.mem.strength*=0.93;if(g.mem.strength<=0.25)g.mem=null;}
  if(P.memory)for(const g of gs){
    const r=st.get(g);
    if(r&&r.K>=3&&r.ks_n>0)g.mem={g,strength:1,born:S.gen,spec:{ag:r.ks_ag/r.ks_n,mhc:r.ks_mhc/r.ks_n}};
  }
  // recambio: los clones más pequeños sin memoria se reemplazan
  const parents=gs.filter(g=>g.lastK>0);
  const totK=parents.reduce((s,g)=>s+g.lastK,0);
  const free=gs.map((g,i)=>({g,i})).filter(o=>!o.g.mem).sort((a,b)=>a.g.n-b.g.n);
  let slot=0;
  for(let v=0;v<P.nVariant&&totK>0&&slot<free.length;v++){
    let u=rng()*totK,p=parents[0];
    for(const g of parents){u-=g.lastK;if(u<=0){p=g;break}}
    const c=variantOf(p);c.n=0.2*p.n;p.n*=0.8;c.mem=null;
    gs[free[slot++].i]=c;
  }
  for(let v=0;v<P.nNaive&&slot<free.length;v++){
    const c=newGenome();c.n=0.5/POP;gs[free[slot++].i]=c;
  }
  let tot=0;for(const g of gs)tot+=g.n;
  for(const g of gs)g.n=tot>0?g.n/tot:1/POP;
  S.memory=gs.filter(g=>g.mem).map(g=>g.mem);
}
/** Tejido continuo: cierra la contabilidad de la ronda sin reiniciar tumor, estroma ni efectores. */
function continueWorld(){
  P=Object.assign({},Pnext);
  S.agents=S.agents.filter(a=>!a.dead);
  for(const a of S.agents){a.kills=0;a.hits=0;a.hk=0;a.aliveTicks=0;a.ks_n=0;a.ks_ag=0;a.ks_mhc=0;}
  S.tick=0;S.snapshot=null;S.disseminated=0;S.egresos=0;S.relapse=false;S.deck=null;S.recIn=0;S.recOut=0;
  // La cohorte de cruce es una ventana móvil de las últimas CROSS_RONDAS rondas: acota la
  // memoria y hace que el observable describa el estado estacionario reciente, no la historia
  // completa, que en una corrida larga quedaría dominada por el transitorio inicial.
  const corte=(S.T||0)-CROSS_RONDAS*P.genTicks;
  if(S.cohorte.length)S.cohorte=S.cohorte.filter(r=>r.t0>=corte);
  S.cells=S.cells.filter(c=>c.alive);
  S.comp0=composition();
  if(!S.agents.length)S.agents=Array.from({length:Math.max(1,P.nSeed)},()=>makeAgent(pickClone()));
}
function endGeneration(cleared){
  const st=cloneStats();
  const ranked=[...st.values()].sort((x,y)=>y.f-x.f);
  const fits=ranked.map(r=>r.f),comp=composition();
  // Observable espacial comparable con imagen multiplex: distancia de cada linfocito vivo
  // a la célula tumoral más cercana, fracción que logró entrar al nido y densidad por
  // compartimento.
  const snap=S.snapshot||spatialSnapshot();
  const dists=snap.dists.slice(),inNest=snap.inNest,liveA=snap.liveA;
  dists.sort((x,y)=>x-y);
  const q=f=>dists.length?dists[Math.min(dists.length-1,Math.floor(f*dists.length))]:null;
  const medDist=q(0.5);
  const [dT,dM,dS]=snap.dens||[null,null,null];
  const surv=S.cells.filter(c=>c.alive&&c.k===1&&!c.dy)
    .map(c=>({mhcGene:c.mhcGene,ag:c.ag,pdl1g:c.pdl1g,soft:c.soft,glyco:c.glyco}));
  S.seed=surv.length>=5?(surv.length>160?surv.sort(()=>rng()-.5).slice(0,160):surv):null;
  // promedio del repertorio: ponderado por frecuencia clonal en modo clonal
  const wsum=P.clonal?S.genomes.reduce((s,g)=>s+g.n,0):POP;
  const mean=k=>S.genomes.reduce((s,g)=>s+g[k]*(P.clonal?g.n:1),0)/wsum;
  // diversidad del repertorio: clonalidad = 1 − entropía de Shannon normalizada
  const fr=S.genomes.map(g=>P.clonal?g.n/wsum:1/POP);
  const Hsh=-fr.reduce((s,p)=>s+(p>0?p*Math.log(p):0),0);
  let memKills=0,naiveKills=0;
  for(const a of S.agents){(a.mem>0?(memKills+=a.kills):(naiveKills+=a.kills));}
  // Memoria en modo GA: los clones que de verdad lisaron dejan descendencia de memoria,
  // con la especificidad del fenotipo que encontraron. En modo clonal la memoria es un estado
  // del propio clon y se actualiza en nextGenerationClonal.
  if(P.memory&&!P.clonal&&P.evolve){
    for(const m of S.memory)m.strength*=0.93;
    S.memory=S.memory.filter(m=>m.strength>0.25);
    for(const r of ranked.filter(r=>r.K>=3&&r.ks_n>0).slice(0,6)){
      S.memory.push({g:cloneG(r.g),strength:1,born:S.gen,
        spec:{ag:r.ks_ag/r.ks_n,mhc:r.ks_mhc/r.ks_n}});
    }
    S.memory.sort((x,y)=>y.strength-x.strength);
    if(S.memory.length>20)S.memory.length=20;
  }
  const nA=S.agents.length;
  S.hist.push({gen:S.gen,best:fits.length?fits[0]:0,
    mean:fits.length?fits.reduce((s,x)=>s+x,0)/fits.length:0,   // media sobre clones evaluados
    tumor:comp.n,cleared,ticks:S.tick,
    kills:S.agents.reduce((s,a)=>s+a.kills,0),hk:S.agents.reduce((s,a)=>s+a.hk,0),
    dead:S.agents.filter(a=>a.dead).length,
    tcr:mean("tcr"),pd1:mean("pd1"),mmp:mean("mmp"),ifng:mean("ifng"),
    squeeze:mean("squeeze"),cxcr4:mean("cxcr4"),kchemo:mean("kchemo"),persist:mean("persist"),
    clones_eval:ranked.length,                 // clones con al menos una célula en el tejido
    clonality:Math.max(0,1-Hsh/Math.log(POP)),
    top_clone:Math.max(...fr),
    disseminated:S.disseminated,
    tumor_soft:comp.soft,tumor_glyco:comp.glyco,tumor_press:comp.press,
    // la distribución completa es lo que se compara contra imagen multiplex, no la mediana
    til_mm2:liveA/((W*H)/1e6),     // linfocitos por mm², comparable con imagen
    til_tumor_mm2:dT,til_margin_mm2:dM,til_stroma_mm2:dS,
    // cociente tumor/margen: ≳1 inflamado, ≪1 excluido (con margen poblado)
    infil_ratio:dT!==null&&dM?dT/dM:null,
    // fracción de los linfocitos de los tres compartimentos que está en el tumor: siempre
    // definida, a diferencia del cociente cuando el margen queda vacío
    til_frac_tumor:snap.cnt&&(snap.cnt[0]+snap.cnt[1]+snap.cnt[2])?snap.cnt[0]/(snap.cnt[0]+snap.cnt[1]+snap.cnt[2]):null,
    area_tumor_mm2:snap.area?snap.area[0]:null,
    /* Lo mismo, contando sólo efectores funcionales. Es lo que de verdad hay que comparar con
     * imagen humana: en PDAC el estroma puede estar lleno de CD8 que ya no matan, de modo que
     * un modelo puede acertar la densidad total y seguir equivocado en lo que importa. Estos
     * observables separan "hay linfocitos" de "hay linfocitos que sirven". */
    fun_tumor_mm2:snap.densF?snap.densF[0]:null,
    fun_margin_mm2:snap.densF?snap.densF[1]:null,
    fun_stroma_mm2:snap.densF?snap.densF[2]:null,
    // fracción funcional de los que están dentro del nido, y del tejido entero
    fun_frac:liveA?(snap.funcs||0)/liveA:null,
    // fracción de los efectores FUNCIONALES que está dentro del nido: el análogo de
    // til_frac_tumor restringido a los que pueden matar, y el observable que debería separar
    // un tumor excluido de uno inflamado mejor que el conteo total
    fun_frac_tumor:snap.fun&&(snap.fun[0]+snap.fun[1]+snap.fun[2])
      ?snap.fun[0]/(snap.fun[0]+snap.fun[1]+snap.fun[2]):null,
    egresos:S.egresos||0,
    // Observable de Carstens 2017: fracción de linfocitos vivos a ≤20 µm de una célula tumoral
    til_prox20:liveA?(snap.prox20||0)/liveA:null,
    // y su densidad, que es lo que el estudio reporta por área
    prox20_mm2:(snap.prox20||0)/((W*H)/1e6),
    n_agents:nA,
    // Cruce del estroma: de los linfocitos que entraron a más de CROSS_D0 µm del borde
    // tumoral, qué fracción llegó a tocar una célula tumoral y en cuánto tiempo (mediana, h).
    // Es el observable que se calibra contra el tiempo de cruce medido en estroma.
    //
    // Se mide sobre una cohorte cerrada, no sobre los agentes vivos al cierre de la ronda. El
    // estimador anterior tomaba S.agents, de donde los muertos ya se habían retirado: el que
    // moría sin llegar salía del denominador mientras el que había llegado seguía contando, y
    // cross_frac tendía a 1 por supervivencia, no por permeabilidad. Un registro de la cohorte
    // sobrevive a la muerte de su linfocito, así que el fracaso se cuenta.
    //
    // Cierra el registro el contacto, la muerte o el agotamiento de la ventana de seguimiento.
    // Los que entraron hace menos de la ventana y siguen vivos sin contacto quedan fuera: aún
    // pueden cruzar, y contarlos como fracasos sesgaría cross_frac a la baja.
    ...(()=>{
      const ahora=S.T||0;
      const win=Math.round((P.crossWindowH>0?P.crossWindowH:P.genTicks*TICK_S/3600)*3600/TICK_S);
      const cerr=S.cohorte.filter(r=>r.tc!==null||r.tEnd!==null||ahora-r.t0>=win);
      const t=cerr.filter(r=>r.tc!==null).map(r=>(r.tc-r.t0)*TICK_S/3600).sort((x,y)=>x-y);
      const muertos=cerr.filter(r=>r.tc===null&&r.tEnd!==null).length;
      const med=a=>a.length?a.sort((x,y)=>x-y)[a.length>>1]:null;
      const cruz=cerr.filter(r=>r.tc!==null);
      // Velocidad implícita del cruce: desplazamiento propio del linfocito entre el tiempo que
      // tardó. Si queda muy por encima de v(ρ) de Sadjadi 2020, el cruce no es migración.
      const vel=med(cruz.filter(r=>r.tc>r.t0&&r.desp!==null)
                        .map(r=>r.desp/((r.tc-r.t0)*TICK_S/60)));
      return {cross_n:cerr.length,
              cross_frac:cerr.length?t.length/cerr.length:null,
              cross_h:t.length?t[t.length>>1]:null,
              // distancia al borde a la que entró la cohorte: sin ella cross_h no se compara
              // con nada, porque cruzar 40 µm y cruzar 150 no son el mismo cruce
              cross_d0:med(cerr.map(r=>r.d0)),
              // desplazamiento propio hasta el contacto, y velocidad implícita (µm/min)
              cross_desp:med(cruz.map(r=>r.desp).filter(v=>v!==null)),
              cross_v:vel,
              // de la cohorte cerrada, qué fracción no cruzó porque murió antes: separa la
              // barrera (no llega) de la vida del efector (no le alcanza el tiempo)
              cross_muerte:cerr.length?muertos/cerr.length:null,
              cross_abierta:S.cohorte.length-cerr.length};})(),
    // origen de los reclutas de la ronda: vasos dentro del tumor (de origen o cooptados) o fuera
    recruits_in:S.recIn||0,recruits_out:S.recOut||0,
    dist_p10:q(0.10),dist_p25:q(0.25),dist_median:medDist,dist_p75:q(0.75),dist_p90:q(0.90),
    dist_n:dists.length,                       // µm al tumor más cercano, mediana
    frac_in_nest:liveA?inNest/liveA:0,
    frac_contacted:nA?S.agents.filter(a=>a.hits>0).length/nA:0,
    // lisis por linfocito por día: comparable con Halle 2016 (2–16, mediana ≈4.5)
    // por linfocito-hora efectivamente vivido, no por duración nominal de la ronda
    kills_per_ctl_day:(()=>{
      const lh=S.agents.reduce((s,a)=>s+a.aliveTicks,0)*TICK_S/3600;
      return lh>0?S.agents.reduce((s,a)=>s+a.kills,0)/lh*24:0})(),
    // κ = tasa de lisis per cápita ÷ tasa de división per cápita, el parámetro de control
    kappa:(()=>{const h=S.tick*TICK_S/3600,K=S.agents.reduce((s,a)=>s+a.kills,0);
      const g=Math.log(2)/P.doublingH*P.accel;
      return h>0&&comp.n>0&&g>0?(K/h/Math.max(1,comp.n))/g:0})(),
    loss:comp.loss,noag:comp.noag,pdl1:comp.pdl1,pdl1g:comp.pdl1g,mhc:comp.mhc,
    relapse:S.relapse,init:S.comp0,
    mem_pool:S.memory.length,mem_kills:memKills,naive_kills:naiveKills,
    mem_agents:S.agents.filter(a=>a.mem>0).length,
    mem_match:(()=>{const m=S.agents.filter(a=>a.mem>0);
      return m.length?m.reduce((s,a)=>s+a.mem,0)/m.length:0})()});
  if(P.evolve){
    if(P.clonal)nextGenerationClonal(st);
    else S.genomes=nextGenerationGA(ranked);
  }
  // campeón: el clon dominante del repertorio (clonal) o el de mayor aptitud (GA)
  const champ=P.clonal?S.genomes.reduce((b,g)=>g.n>b.n?g:b,S.genomes[0])
                      :(ranked.length?ranked[0].g:S.genomes[0]);
  S.champ=cloneG(champ);S.gen++;
  if(P.continuo&&!cleared)continueWorld();
  else initWorld();
}


/* ===================== API del arnés ===================== */
export {W,H,NIN,NH,NOUT,NW,POP,TICK_S,PRESETS,S,initWorld,step,composition,fitness};
export function getParams(){return P}

/* Parámetros por omisión, tal como los define la página. configure() parte de aquí en cada
 * llamada con reset: antes partía de lo que hubiera dejado la llamada anterior, de modo que un
 * parámetro fijado en una réplica (evolve:0, clonal:0, ...) se filtraba a la siguiente que
 * corriera en el mismo proceso. */
const P_DEFAULT=Object.assign({},P);

/** Fija microambiente y semilla sin tocar los genomas: para experimentos sobre una población dada.
 *  reset:false conserva los parámetros vigentes y sólo aplica los nuevos (intervenciones). */
export function configure({preset="pdac",params={},genTicks=2300,cap=620,seed=1,reset=true}={}){
  if(seed!==null)setSeed(seed);
  if(reset){S.hist=[];S.gen=0;S.champ=null;S.seed=null;S.relapse=false;S.memory=[];S.deck=null;S.T=0;S.sd=null;
    for(const k of Object.keys(Pnext))delete Pnext[k];Object.assign(Pnext,P_DEFAULT);}
  Object.assign(Pnext,{cap,genTicks},PRESETS[preset]||{},params);
}

/**
 * Corre una réplica completa: una población evoluciona `generations` rondas
 * en un microambiente dado. Devuelve el historial por generación y el campeón final.
 * @param {{preset?:string, params?:object, generations?:number, seed?:number, genTicks?:number}} opt
 */
export function runReplicate(opt={}){
  const {generations=40}=opt;
  S.genomes=null;
  configure(opt);
  initWorld();
  for(let g=0;g<generations;g++){while(!step());}
  return {hist:S.hist.slice(),champion:S.champ&&{
    genes:{tcr:S.champ.tcr,pd1:S.champ.pd1,mmp:S.champ.mmp,ifng:S.champ.ifng,
      squeeze:S.champ.squeeze,cxcr4:S.champ.cxcr4,kchemo:S.champ.kchemo,persist:S.champ.persist},
    w:Array.from(S.champ.w,v=>+v.toFixed(5))}};
}
