# immune-hunters

Linfocitos virtuales que evolucionan en un microambiente tumoral. Una población de células
inmunes, cada una con un puñado de rasgos interpretables —proteólisis, deformabilidad del
núcleo, adhesión, umbral de reconocimiento—, evoluciona por selección a lo largo de rondas
sucesivas mientras el tumor prolifera, muta y es editado por la presión que ellas mismas
ejercen. El controlador neuronal con el que empezó el proyecto se retiró tras medir que no
batía a una caminata sesgada; el porqué está documentado más abajo como resultado negativo.

El modelo corre en dos lugares con **el mismo código**: una página interactiva para
explorar e inspeccionar, y un arnés de línea de comandos para barridos reproducibles en
el cluster. `sim/core.mjs` se extrae automáticamente de `web/index.html`, así que no hay
dos implementaciones que se desincronicen.

```
web/index.html            modelo + interfaz (fuente única del modelo)
sim/core.mjs              núcleo extraído, sin DOM, con PRNG sembrado
sim/run.mjs               arnés de barrido → CSV ordenado
tools/extract-core.py     regenera sim/core.mjs desde la página
cluster/correr.sh         corridas largas en el servidor (invariantes primero, tope de 25 hilos)
analysis/analyze.py       resumen entre semillas y figuras
analysis/signos.mjs       validaciones de signo contra resultados publicados, con veredicto
analysis/ensayos.mjs      banco de ensayos virtuales: desenlaces clínicos conocidos, con marcador
analysis/calibrar.mjs     barrido de calibración de la barrera estromal → CSV de observables
analysis/calibrar_score.py  puntuación contra los objetivos de imagen
analysis/objetivos_pdac.json  bandas objetivo, cada una con su fuente
data/                     salidas (no versionadas)
```

## El modelo

## La infiltración es un flujo

Los efectores no son una dotación fija que se reparte al inicio: **extravasan de los vasos
durante toda la ronda**, a una tasa que depende de la perfusión local, de la quimiocina y de la
activación endotelial por IFN-γ. La ronda arranca con `nSeed` linfocitos y la densidad se
construye sola. Eso cambia el estatus de una cantidad central: la densidad de linfocitos deja de
ser un parámetro que uno fija y pasa a ser un **resultado medible**, comparable con el conteo
por mm² de la imagen multiplex.

Una fracción de los vasos (`vesselIn`) es intratumoral, porque son los únicos que el estrés
sólido puede colapsar; con toda la vasculatura peritumoral, la compresión no tiene por dónde
excluir inmunidad.

**Lo que sale.** El contraste frío/caliente emerge sin ajustarlo: 240 y 225 linfocitos/mm² en
melanoma y mama triple negativo, contra 63 en páncreas. **Lo que no sale**: la compresión
vascular por estrés sólido no produce exclusión medible, ni siquiera con vasos intratumorales,
porque con la vascularidad del preset de PDAC hay apenas uno o dos y su contribución se pierde
frente a los peritumorales. El modelo dice que esa ruta necesitaría mucha más vasculatura
intratumoral para pesar; queda como predicción a contrastar, no como mecanismo demostrado.

Dos censuras a tener presentes: la densidad satura el tope de cómputo `maxAgents` en los
microambientes calientes, así que el contraste real es mayor que el que muestra el modelo; y el
repertorio circulante del que salen los reclutas tiene tamaño fijo, sin diversidad de TCR ni
expansión clonal en ganglio.

## Mecánica del tumor

El tumor no es un objeto pasivo que prolifera y muta: tiene mecánica propia, heredable y bajo
selección. Esto es lo que distingue al modelo, y la razón es que las rutas de escape mecánicas
se estudian poco frente a las moleculares.

**Mecánica celular por pares, al modo de PhysiCell.** Repulsión al solaparse y adhesión de corto
alcance, integradas con dinámica sobreamortiguada. La presión por célula es la suma de las
repulsiones y es la que inhibe la división por contacto, en lugar del conteo de vecinos que se
usaba antes. El estrés sólido del tejido sale de esa presión real, y comprime los vasos.

**Dos rasgos mecánicos heredables del tumor, con su compromiso:**

| rasgo | ventaja | costo | fundamento |
|---|---|---|---|
| blandura cortical | resiste la lisis; se deforma mejor para invadir | se comprime más y deja de dividirse antes bajo presión | Tello-Lafoz et al., *Immunity* 2021: los blancos con más actomiosina son más susceptibles a CTL y NK |
| glicocálix | estorba físicamente la sinapsis y aleja el contacto | radio efectivo mayor, más presión, menos división | mecánica del glicocálix en evasión inmune |

**Resultado: inmunoedición mecánica.** Con 3 semillas y 28 generaciones, bajo presión inmune el
glicocálix sube a 0.381 frente a 0.237 en el control sin lisis, y es más alto en las tres
semillas. La blandura sube a 0.366 frente a 0.289, pero de forma inconsistente entre semillas.
Es decir, **la vía del glicocálix aparece como ruta de escape seleccionable, junto a la pérdida
de antígeno y la de MHC-I**; la de la blandura todavía no se distingue del ruido. Con n = 3
esto es una señal, no un resultado: necesita el barrido del cluster.

```bash
node -e 'import("./sim/core.mjs").then(m=>{ ... })'   # ver analysis/validate.mjs
```

## Mecanobiología del microambiente, con parámetros medidos

La barrera estromal no es un factor de frenado inventado: es física con fuente.

| Ley | Implementación | Fuente |
|---|---|---|
| Velocidad contra densidad de colágeno | v(ρ) = 13.4 − 1.6ρ µm/min, con ρ∈[1,6] mg/mL | Sadjadi et al., *Biophys J* 2020 (10.2 / 7.2 / 5.4 µm/min a 2 / 4 / 5 mg/mL) |
| Límite estérico de poro | migración abolida bajo ~3 µm² de sección, modulable por proteólisis (MMP) y deformabilidad nuclear | Wolf et al., *J Cell Biol* 2013 |
| Guía por contacto | fibras alineadas torcen el rumbo y aceleran a lo largo del eje; cápsula tangencial (TACS-2) atrapa, fibras radiales (TACS-3) abren vías | Salmon et al., *JCI* 2012 |
| Retención por quimiocina | CXCL12 de iCAF frena al linfocito; `cxcr4block` simula AMD3100 | Feig et al., *PNAS* 2013 |
| Citotoxicidad aditiva | la muerte requiere ≥3 golpes subletales que se reparan con vida media de 50 min | Weigelin et al., *Nat Commun* 2021 |
| Rigidez | E = 0.8 + 10·colágeno·(0.5+0.5·entrecruzado) kPa; mecanotransducción de CAF y sinapsis | páncreas normal ~1–2 kPa, PDAC ~10 |

Comprobación independiente: con estos parámetros, y **sin ajustarlos a ese dato**, la tasa
de lisis converge a 2.5–4.9 células por linfocito por día en el preset de tejido laxo, dentro
del rango medido in vivo de 2–16 (mediana ≈4.5) de Halle et al., *Immunity* 2016. En el preset
desmoplásico cae a 0.3–1.1, que es el fenotipo de exclusión.

**Dualidad del estroma.** Los CAFs son agentes con estado continuo myCAF↔iCAF. El myCAF deposita
colágeno y entrecruzado, que confina al tumor y excluye al linfocito; el iCAF secreta CXCL12
retentiva. La rigidez y el TGF-β empujan hacia myCAF, la cercanía al tumor hacia iCAF. El estrés
sólido comprime los vasos, de modo que el estroma también asfixia al tumor, y al soltarse el
confinamiento la célula tumoral se vuelve migratoria.

## El modelo y la red

Cada linfocito lleva una red recurrente 25→12→5: cuatro de sus entradas son copia de su
propia capa oculta en el paso anterior, así que tiene **memoria de trabajo** y la evolución
puede moldear una búsqueda sostenida en lugar de pura reacción. Percibe el gradiente de quimiocina al frente y a
los lados, la densidad de colágeno aquí y adelante, TGF-β, oxígeno, supresión local por
Treg, el blanco más reconocible de su entorno (ángulo, distancia, grado de reconocimiento),
si está acoplado, su energía y su agotamiento. Decide giro, velocidad, formar sinapsis y
secretar MMP. La detección de blancos ocurre a **14 µm, escala de contacto**: no hay
teledetección, así que encontrar el tumor exige quimiotaxis y búsqueda.

Cuatro genes evolucionan, cada uno con su costo:

| gen | qué hace | qué cuesta |
|---|---|---|
| sesgo TCR↔NKR | reparte un mismo recurso entre reconocer antígeno sobre MHC-I y reconocer su ausencia | ningún clon cubre los dos modos de escape a la vez |
| PD-1 | alto, resiste la autorreactividad | alto se agota frente a PD-L1; bajo abre cross-reactividad de baja avidez contra epitelio sano |
| MMP | degrada colágeno y permite cruzar el estroma | energía, y los CAFs reponen la matriz |
| IFN-γ | restaura la presentación de MHC-I y crea blancos para el brazo TCR | induce PD-L1 y le quita blancos al brazo NKR |

**Memoria inmunológica.** Al cerrar cada ronda, los clones que de verdad lisaron dejan
descendencia de memoria que guarda el fenotipo de lo que encontraron. Se reclutan en rondas
siguientes (8 de 36 plazas), alcanzan antes su tasa lítica, resisten mejor el agotamiento y
una fracción ya reside en el tejido en vez de extravasar. La ventaja de un clon tipo T exige
que el antígeno contra el que se formó siga presentado; los clones tipo NK conservan una
ventaja entrenada, débil y no específica. La memoria se desgasta un 7% por ronda.

El microambiente tiene vasos por donde los linfocitos extravasan, un núcleo hipovascular
e hipóxico donde la lisis rinde menos, CAFs que siguen el frente invasor y lo encapsulan,
y Tregs que patrullan el borde. La muerte requiere sinapsis sostenida y apoptosis con
retraso. El tumor hereda MHC-I, antígeno y punto de ajuste de PD-L1 con mutación al
dividirse, y entre rondas la lesión recidiva desde los clones residuales, de modo que
cada población enfrenta el tumor que ella misma editó.

Unidades: 1 paso = 20 s, 1 px = 1 µm, campo de 900 × 675 µm, ronda de 2300 pasos ≈ 12.8 h.

**Lo que está comprimido o ausente.** La proliferación va acelerada ~50× respecto a un
tiempo de duplicación de días. La selección actúa sobre la red completa de un clon entre
rondas: no es maduración de afinidad ni expansión clonal. No hay ganglio linfático, cebado
por dendríticas, memoria, anticuerpos, complemento, macrófagos ni más checkpoints que
PD-1/PD-L1. La geometría es 2D y la difusión isotrópica, sin flujo intersticial. Los
parámetros son plausibles en orden de magnitud, no ajustados a datos: esto es un banco de
hipótesis, no un predictor.

## Correr un barrido

Sin dependencias más allá de Node ≥ 18:

```bash
# una condición, 10 semillas
node sim/run.mjs --preset pdac --seeds 10 --generations 40 --out data/pdac.csv

# rejilla de parámetros
node sim/run.mjs --preset pdac \
  --sweep stroma=0.1,0.5,0.9 --sweep antigen=0.2,0.5,0.8 \
  --seeds 20 --generations 60 --jobs 16 \
  --out data/sweep.csv --champions data/champions.jsonl

node sim/run.mjs --help
```

Presets: `pdac` (desmoplásico, hipovascular, frío, glándulas pequeñas dispersas), `tnbc`
(proliferativo, PD-L1 alto), `mel` (muy antigénico, control caliente). Cualquier parámetro del
preset se puede barrer: `stroma`, `xlink`, `tacs`, `confine`, `caf`, `icaf`, `vessel`,
`mhcLoss`, `antigen`, `pdl1`, `tgf`, `treg`, `doublingH`, los de arquitectura (`nidos`,
`nidoUm`, `separaUm`, `lesionUm`, `mvd`, `vesselClearUm`), los de confinamiento mecánico
(`ecmYield`, `ecmBlock`), los de macrófagos (`macro`, `macroCapt`, `macroMin`),
más `policy` (1 = red recurrente, 0 = control nulo de caminata
persistente quimiotáctica), `cxcr4block` (bloqueo tipo AMD3100), `evolve` (0 congela los
genomas, **obligatorio al probar intervenciones**), `accel` (aceleración declarada de la
proliferación) y
`memory` (0/1, reclutamiento de memoria), `memBonus` (0/1, ventaja secundaria sin tocar el
reclutamiento) y `agLoss` (tasa de pérdida de antígeno; 0 la congela).

### Auditoría previa al cluster

Antes de gastar una reserva se auditó lo que se iba a ejecutar allá. Cuatro fallas habrían
costado horas de cómputo:

| falla | consecuencia en el cluster | corrección |
|---|---|---|
| `eval.mjs` escribía el CSV sólo al terminar | un job que toca el límite de pared perdía todo lo calculado | escribe cada punto en cuanto termina, y `--resume` retoma un archivo existente |
| un punto que lanzara excepción tumbaba la corrida completa | tras horas, `rows.map` fallaba sobre un hueco y no quedaba nada | el punto se registra con salidas vacías, el worker caído se repone y su trabajo se reencola |
| `fases.sbatch` usaba `python3` sin verificarlo | el array entero fallaría en nodos sin python en el PATH | la fila se calcula con `awk` |
| `sobol.sbatch` corría el Sobol completo aunque hubiera hecho el tamizaje | el costo es N·(2k+2): 19 parámetros en vez de 8 más que duplica la reserva | `--from-screen` lee la inercia de Morris y muestrea sólo lo que sobrevive |

También se corrigieron dos defectos del modelo que el muestreo habría explorado:

- La puerta estérica de poro era una sigmoide que **nunca llegaba a cero**: con sección nula
  seguía dejando pasar ~29% de la velocidad, lo que contradice el límite físico de Wolf 2013.
- `doublingH` sin guarda daba tasa de división infinita si el muestreo tocaba cero.

Y se eliminó el término `appr`, que ya no entraba en la aptitud pero seguía calculándose.

El flujo completo se verificó de punta a punta en pequeño: tamizaje de Morris, reducción de
dimensión, muestreo de Saltelli y análisis de Sobol.

### Auditoría de métodos: defectos encontrados y corregidos

| defecto | por qué importaba | corrección |
|---|---|---|
| la aptitud incluía un término de cercanía (`3·appr`) | premiaba acercarse al tumor en vez de lisarlo, y la política lo explotaba | aptitud = lisis − `wHealthy`·daño al sano, con el peso explícito y barrible |
| el colágeno depositado por CAFs se acumulaba sin recambio | la matriz tendía a saturarse a 1 en rondas largas | `ecm0` decae hacia el basal del preset; hay recambio |
| la división se limitaba contando vecinos dentro de 11 µm | no era mecánica sino un recuento arbitrario | inhibición por contacto según la presión mecánica real |
| la semilla de recidiva no transmitía los rasgos mecánicos | se reiniciaban cada ronda, de modo que no podían estar bajo selección | la semilla transmite blandura y glicocálix |
| toda la población de linfocitos moría en cada ronda | el observable espacial quedaba inmedible y la tasa se calculaba sobre horas que nadie vivió | gasto energético escalado por `burn`; la tasa es por linfocito-hora vivido |
| la distancia al tumor se reportaba sólo como mediana, y al cierre de la ronda | lo que se compara con imagen multiplex es la distribución, y al cierre ya no hay agentes vivos | instantánea a media ronda con percentiles 10/25/50/75/90 |
| constantes arbitrarias embebidas | no eran barribles ni auditables | expuestas como parámetros (`wHealthy`, `pressCrit`, `soft0`, `glyco0`, `immunity`) |

El parámetro `immunity:0` deja a los linfocitos presentes pero incapaces de lisar, y es el
control de selección que permite distinguir deriva de inmunoedición.

### Estado de validación: qué sobrevive y qué no

El modelo de agente es una **caminata persistente con sesgo quimiotáctico y arresto al
contacto**, con ganancia y persistencia evolucionadas. Se adoptó tras comprobar que supera a un
controlador neuronal recurrente (abajo), y porque ocho rasgos interpretables son calibrables
mientras que 365 pesos no lo son.

**Lo que resiste.** Con la mecánica parametrizada desde Sadjadi 2020 y Wolf 2013, y sin ajustar
a ese dato, la tasa de lisis cae dentro del rango medido in vivo de Halle 2016 (2–16 por
linfocito por día) en los tres microambientes: melanoma 4.9, mama triple negativo 4.3,
páncreas 2.9, cerca de la mediana medida de 4.5. Los rasgos evolucionados divergen de forma marcada entre microambientes, de modo
que el modelo discrimina contextos.

**Lo que NO resiste, y es lo importante.** Al cambiar el modelo de agente por el mejor, tres
resultados cualitativos que el modelo producía antes **se invirtieron**:

| resultado | con controlador neuronal | con caminata |
|---|---|---|
| depleción estromal | empeora el tumor (reproduce HALO-301) | lo mejora: 190 → 125 |
| memoria inmunológica | mejora el control | lo empeora: 118 → 163 |
| CXCR4 / retención | evoluciona a la baja (apoya AMD3100) | evoluciona al alza, 0.82 en PDAC |
| exclusión en PDAC | linfocitos fuera del nido | 33% entra al nido |

Ninguna de esas conclusiones era robusta al modelo de agente: dependían de que el brazo efector
fuera ineficaz. **Hoy el modelo no está lo bastante restringido como para que ninguna de sus
afirmaciones cualitativas sea confiable.** Antes de usarlo para sostener algo hay que (1) correr
el análisis de sensibilidad global en el cluster, (2) fijar con medición los pocos parámetros
que resulten influyentes —en particular la eficacia efectora, la tasa de diseminación y los
valores de MMP y deformabilidad que gobiernan la permeabilidad de la matriz— y (3) volver a
correr `analysis/validate.mjs`.

```bash
node sim/smoke_test.mjs                               # once invariantes del núcleo
node analysis/validate.mjs todo --seeds 5 --generations 25
```

`sim/smoke_test.mjs` comprueba invariantes, no que el programa no truene: reproducibilidad,
rangos de los genes, que la población no se extinga entera, que el observable espacial se pueda
medir, que `immunity:0` apague de verdad la lisis, que los rasgos mecánicos se hereden entre
rondas y que `evolve:0` congele los genes. Cada uno de esos puntos corresponde a un error real
que estuvo produciendo resultados interpretables sin lanzar ninguna excepción. **Correrlo
después de cada cambio al núcleo.**

### Correcciones de física, y por qué la exclusión sigue sin reproducirse

Cinco defectos mecánicos se diagnosticaron con medición, no por inspección:

| defecto | cómo se detectó | corrección |
|---|---|---|
| la proteólisis añadía una apertura constante de 7 µm² | con colágeno 0.9, `mmp=0.5` daba 3.63 µm² contra un crítico de 3.0, así que secretar MMP abría la barrera por densa que fuera la matriz | la MMP reduce la **densidad efectiva**, no añade apertura: 0.13 → 2.12 → 7.58 µm² para mmp 0 → 0.5 → 1 |
| el estrés sólido nunca pasaba de 0.24 y no comprimía nada | medido en los vasos: compresión del 1% | las células crecen antes de dividirse y el estrés usa un cierre continuo por empaquetamiento; con `confine` de 0 a 1 la perfusión intratumoral cae de 1.00 a 0.75 |
| un solo vaso intratumoral producía más reclutas que seis periféricos | quimiocina 0.93 en el intratumoral contra 0.02–0.05 en los periféricos, a 240–300 µm | los vasos peritumorales se colocan en el estroma externo, con quimiocina de 0.21–0.58 |
| la banda desmoplásica era una cáscara de 20–40 µm | el linfocito la cruzaba en 2 h de una ronda de 12.8 h | compartimento ancho con los nidos embebidos |
| la guía por fibras era un multiplicador débil de la rapidez | la quimiotaxis la dominaba sin dificultad | movilidad anisotrópica: libre a lo largo de la fibra, bloqueada al 92% a través |

**Y aun así el modelo no reproduce la exclusión.** Con los rasgos congelados, la fracción de
linfocitos periféricos que alcanza el nido pasa de 3% con `mmp=0` a 90% con `mmp=0.3`, y la
evolución lleva `mmp` a 0.72. Variar la alineación de fibras de 0 a 0.8 da 61, 60, 90, 66 y
77%: ruido, sin tendencia.

La razón es cuantitativa y conviene enunciarla porque define el siguiente paso. En una ronda
de 12.8 h, con quimiotaxis tirando hacia adentro y unos 100 µm de estroma que cruzar, basta
una velocidad radial de 0.3 µm/min para llegar. La exclusión real no es impermeabilidad sino
un **estado estacionario de semanas** donde el flujo que entra se equilibra con la muerte: para
reproducirla, el tiempo de cruce tiene que ser mucho mayor que la vida del efector, es decir
una barrera del orden de veinte veces más restrictiva, o un estroma mucho más grueso, o rondas
mucho más largas. No se ajustó ningún parámetro para forzar el resultado.

### La distribución espacial como blanco de calibración

La mediana de distancia del linfocito al tumor queda en 7 µm en páncreas, 56 en mama y 84 en
melanoma, con 87, 83 y 61% dentro del nido. El orden entre microambientes es el contrario al
observado en imagen multiplex humana. Esa distribución es el blanco de calibración, y los
parámetros que la gobiernan son los que el análisis de sensibilidad debe ordenar.

### Calibración de la barrera estromal contra imagen de PDAC humano

El blanco es la distribución espacial: densidad de CD8 por compartimento (`til_tumor_mm2`,
`til_margin_mm2`, `til_stroma_mm2`), fracción intraepitelial (`til_frac_tumor`) y cruce del
estroma (`cross_frac`, `cross_h`). Los parámetros son tres de arquitectura —`separaUm` (la banda estromal entre glándulas),
`nidoUm` (su diámetro) y `macroCapt` (retención por macrófagos)—, el influjo (`recruit`), y
cuatro de movilidad y
residencia: `guideChemo` (la matriz apaga la quimiotaxis), `lifeH` (residencia del efector),
`cooptUm` (cooptación vascular) y `dwellMin` (desprendimiento de la sinapsis improductiva),
todo en el régimen `continuo`. Los de arquitectura van primero porque el piloto mostró que
dominan: con una masa confluente ninguno de los de movilidad movía el fenotipo.

```bash
node analysis/calibrar.mjs --diseno lhs --n 384 --seeds 3 --quema 10 --conservar 6 --jobs 25
python3 analysis/calibrar_score.py analysis/calibracion.csv \
    --objetivos analysis/objetivos_pdac.json --outdir analysis/figs
bash cluster/correr.sh calibrar 25        # las dos cosas, reanudable
```

Correr y puntuar están separados a propósito: los observables cuestan horas y la puntuación
cuesta segundos, así que corregir un objetivo o ensanchar una tolerancia no obliga a recalcular.
`analysis/objetivos_pdac.json` lleva cada banda con su fuente, su n y su técnica, y el script se
niega a puntuar un objetivo sin cita.

Dos condiciones hacen válida la comparación. `evolve:0` es obligatorio: con el repertorio libre
la evolución sube `mmp` y `squeeze` hasta compensar cualquier barrera, y los parámetros dejan de
ser identificables. Y `continuo:1` con rondas de quema, porque lo que mide la imagen es un
estado estacionario entre influjo y pérdida; la columna `deriva` reporta la pendiente de
`til_frac_tumor` sobre la ventana conservada y el puntuador descarta las réplicas que no llegaron.

**Primero hubo que arreglar el observable.** `cross_frac` se medía sobre los agentes vivos al
cierre de la ronda, de donde los muertos ya se habían retirado: el linfocito que moría sin llegar
salía del denominador mientras el que había llegado seguía contando, y la fracción tendía a 1 por
supervivencia, no por permeabilidad. Ahora se mide sobre una cohorte cerrada cuyo registro
sobrevive a la muerte del linfocito, con ventana de seguimiento explícita (`crossWindowH`) y
censura declarada. El denominador casi se triplica, y con `lifeH:2` la fracción cae de ~1.0 a
0.56, con el 44% muriendo sin cruzar. La invariante 20 del `smoke_test` impide que el estimador
sesgado regrese.

El tiempo de cruce también medía otra cosa: la velocidad radial implícita llegaba a 34 µm/min,
imposible para un linfocito en colágeno. Lo que se movía era el borde del tumor, no el linfocito.
Ahora el registro guarda el desplazamiento propio y `cross_v` lo reporta como velocidad: queda en
2–3.6 µm/min, coherente con v(ρ) de Sadjadi 2020 en colágeno denso. `cross_h` sólo se interpreta
junto con `cross_d0`, porque cruzar 45 µm y cruzar 150 no son el mismo cruce.

**Lo que dice el piloto, y es un resultado negativo.** Diez puntos del hipercubo × 2 semillas,
con el repertorio congelado, cubriendo los cuatro parámetros en todo su rango:

| observable | rango alcanzado | fenotipo humano de PDAC |
|---|---|---|
| `til_frac_tumor` | 0.79 – 0.96 | excluido: la mayoría del CD8 fuera del nido |
| `til_stroma_mm2` | 0 – 1.3 | el estroma es donde se acumula el CD8 |
| `infil_ratio` (tumor/margen) | 7.1 – 31 | ≪ 1 |
| `cross_frac` | 0.86 – 1.00 | — |

Ningún punto del rango se acerca al fenotipo excluido, y la variación entre puntos es menor que
la variación entre semillas. **Estos cuatro parámetros no pueden producir exclusión**, así que
calibrarlos contra la imagen daría un óptimo espurio: el mejor punto de una superficie que nunca
toca el blanco.

La causa está arriba del punto donde actúan, y es geométrica. Al llegar al estado estacionario el
tumor crece hasta englobar su propia vasculatura: de siete vasos, cuatro quedan dentro de la
máscara tumoral o a menos de 50 µm del borde, y la mediana de los reclutas entra por vasos ya
clasificados como intratumorales (hasta el 93% en algunos puntos). El linfocito se deposita
dentro del nido o en su borde, de modo que **no hay estroma que cruzar**: la densidad del
compartimento 50–150 µm es cero porque nadie lo habita, no porque nadie lo atraviese. La
arquitectura del PDAC humano es la contraria, nidos pequeños y dispersos en una banda
desmoplásica ancha, y esa diferencia de arquitectura domina sobre cualquier ajuste de movilidad.

El paso siguiente no es muestrear más fino sino cambiar la arquitectura: sembrar nidos múltiples
y pequeños en vez de una masa confluente, y fijar la posición de los vasos respecto al borde en
el régimen continuo. Hasta entonces `til_frac_tumor` no es calibrable con estos parámetros.

Una advertencia de lectura: `recruits_in` y `recruits_out` no son una partición fija entre puntos.
Subir `cooptUm` reclasifica vasos peritumorales como cooptados, de modo que el reparto cambia
porque cambió la etiqueta, no porque cambiara el reclutamiento. No comparar esas dos columnas
entre valores distintos de `cooptUm`.

### La arquitectura glandular, y por qué era la causa de raíz

El piloto de calibración dijo que los cuatro parámetros de movilidad no podían producir
exclusión en ningún punto de su rango, y que la causa estaba aguas arriba. Lo estaba, y era
geométrica: el modelo hacía crecer **una masa confluente única** que terminaba englobando su
propia vasculatura, de modo que el linfocito se depositaba dentro del nido y no quedaba estroma
que cruzar. El compartimento de 50–150 µm salía vacío porque nadie lo habitaba, no porque nadie
lo atravesara.

El PDAC convencional no es una masa: son glándulas infiltrantes de menos de 500 µm —decenas a
~200 µm en la mayoría; la variante de conducto grande es menos del 10% de los casos— dispersas
en un estroma que ocupa el 40–80% del área del tejido. Ahora el tejido se siembra así, y la
arquitectura es parte del preset, no un detalle de implementación:

| parámetro | qué fija | de dónde sale |
|---|---|---|
| `nidos`, `nidoUm` | cuántas glándulas y de qué diámetro | histopatología del PDAC convencional (glándulas <500 µm) |
| `separaUm` | la banda estromal entre glándulas | **hueco**: la literatura no da la separación típica, es parámetro libre |
| `lesionUm` | radio dentro del cual se dispersan | fracción estromal del 40–80% del área |
| `mvd` | vasos por mm², ya no un entero a mano | 21–54 vasos/mm² por recuento CD34 en PDAC resecado (n=49) |
| `vesselClearUm` | distancia mínima vaso–borde del nido | en PDAC los vasos quedan comprimidos en el estroma, separados del epitelio |
| `macro`, `macroCapt`, `macroMin` | macrófagos perivasculares que retienen CD8 | Peranzoni 2018, *PNAS* 115:E4041 |

**Tres defectos tuvieron que arreglarse para que la arquitectura sobreviviera a la simulación**,
y los tres se diagnosticaron midiendo, no por inspección:

| defecto | cómo se detectó | corrección |
|---|---|---|
| la matriz amortiguaba el desplazamiento pero no lo resistía | la presión por célula llegaba a 0.48 (p90) contra un crítico de 1.0: la inhibición por contacto nunca se disparaba | tensión de fluencia (`ecmYield`): por debajo de ella la matriz aguanta y sólo el excedente de fuerza desplaza |
| la división colocaba la hija a 6 µm sin consultar a la matriz | la fuga no era mecánica sino mitótica: la glándula se expandía dividiéndose hacia afuera por denso que fuera el colágeno | la hija necesita sitio donde la matriz ceda (`ecmBlock`); si no lo hay, no hay división y la presión se acumula |
| el tope `cap` de 620 venía del modelo de masa única | con 228 células sembradas, la holgura se gastaba en que las glándulas crecieran hasta fusionarse (área 0.055 → 0.124 mm² en 8 rondas) | cada preset lleva la capacidad de carga de lo que siembra |

Ninguno de los tres bloquea la vía de escape: la célula invasiva se mueve por su propio rumbo
guiado por fibra (go-or-grow), así que el confinamiento impide la expansión en masa pero no la
invasión individual, que es la disociación que describe la biología.

**Lo que cambió, medido.** Con el tejido continuo y el repertorio congelado, el área tumoral
pasa de crecer 2.3× en ocho rondas a quedarse en 0.050 mm², la fracción de linfocitos dentro del
nido baja de 0.85 a ~0.63, y el compartimento estromal deja de salir vacío (1–8 células/mm²
frente a 0 antes). Un tanteo de siete condiciones movió `til_frac_tumor` entre 0.545 y 0.741,
donde antes el rango completo era 0.79–0.96 hiciera uno lo que hiciera.

**Pero ese tanteo tenía dos semillas, y no sobrevivió a cuatro.** La lectura inicial fue que
depletar macrófagos subía la infiltración de 0.63 a 0.74, que es el signo de Peranzoni 2018. Con
ocho semillas pareadas y repertorio congelado (`analysis/signos.mjs`) el signo se parte por la
mitad, cuatro arriba y cuatro abajo. Era ruido de dos semillas. Lo mismo con el bloqueo de
CXCR4, donde la media y el conteo de semillas apuntan en direcciones distintas.

La conclusión no es que los mecanismos estén mal implementados, sino que **a su intensidad por
omisión son inertes**: la retención por macrófagos (`macroCapt` 0.04) y la retención por CXCL12
no bastan para mover la distribución espacial. Por eso `macroCapt` entra al barrido de
calibración con un rango que llega a 0.20, y por eso ninguna afirmación sobre esos dos
mecanismos debe hacerse antes del barrido.

### Exclusión funcional: seis hipótesis falsadas y la que quedó en pie

La fracción de linfocitos dentro del nido no se movía de ~0.65 hiciera uno lo que hiciera. Seis
mecanismos, uno por uno, con cuatro semillas y el repertorio congelado:

| hipótesis | mecanismo | resultado |
|---|---|---|
| el estroma es estrecho | `separaUm` 20 → 180 µm | **falsada**: sin efecto, aun con el tumor ocupando el 2% de la lesión |
| falta una barrera al entrar | membrana basal `bm` 0 → 0.95 | **falsada**: con ~2300 pasos por ronda el linfocito reintenta sin límite |
| el nido los llama | `chemoBasal` 0.30 → 0 | **falsada**: sin gradiente se acumulan igual |
| la sinapsis los atrapa | `dwellMin` 0 → 40 min | **falsada**: sólo suelta las improductivas |
| vuelven a enganchar sin pausa | rearme `rearmMin` 0 → 90 min | **falsada**: lo empeora |
| el estroma es una zona de inanición | `feed` basal 0 → 0.0015 | **falsada**: sube todas las densidades, la razón no cambia |

Cada falsación cerró una familia de explicaciones, y la quinta dio el dato que importaba: **el
76% de los linfocitos del tejido estaba en sinapsis en cualquier instante**. El nido no atraía,
absorbía. Pero soltar la sinapsis tampoco bastó, porque el problema estaba antes: midiendo las
densidades por compartimento salió un gradiente de **263 / 38 / 16 células por mm²** entre nido,
margen y estroma —16×, y con el signo invertido respecto al humano, donde el estroma tiene más
que el nido.

**Lo que quedó en pie es dónde nace el linfocito.** Sembrados con 18 µm de holgura, 9 de 13
vasos terminan dentro de la máscara tumoral o en su margen, porque el tumor crece un 34% sobre
lo sembrado y se los come. El linfocito se extravasa pegado al nido, y ningún mecanismo
posterior puede deshacer dónde nació. Es la misma clase de defecto que la masa confluente del
principio: geometría, no movilidad.

Con los vasos empujados al estroma (`vesselClearUm` 200 µm) y el agotamiento acoplado al
tránsito, aparece lo que se buscaba:

| | `vesselClearUm` 18 | `vesselClearUm` 200 |
|---|---|---|
| fracción de efectores **funcionales** en el nido | 0.39 [0.21, 0.65] | **0.19 [0.06, 0.34]** |
| efectores funcionales en estroma (cél/mm²) | 4.6 | 11.6 |

Baja en **8 de 8 semillas pareadas**, todas. Y el contraste que cierra el argumento:
`til_frac_tumor` es idéntico en las dos columnas (0.57 y 0.57), así que el conteo total es
ciego a un efecto que el conteo funcional separa limpiamente. El efector nace lejos, acumula exposición a TGF-β e hipoxia mientras
cruza, y los pocos que llegan competentes son minoría: **exclusión funcional sin que nada impida
el paso**, que es la hipótesis de estado estacionario escrita sobre la función en vez de sobre
la posición.

Esto obliga a cambiar el observable. `til_frac_tumor` cuenta linfocitos; `fun_frac_tumor` cuenta
los que todavía pueden matar, y es el único de los dos que distingue los dos regímenes. En PDAC
humano el estroma está lleno de CD8 disfuncionales, así que un modelo puede acertar la densidad
total y seguir equivocado en lo que importa. Los observables nuevos (`fun_tumor_mm2`,
`fun_margin_mm2`, `fun_stroma_mm2`, `fun_frac`, `fun_frac_tumor`) son el equivalente de un
multiplex con PD-1/TOX, y son los que hay que calibrar.

Mecanismos añadidos, todos con valor por omisión que reproduce el comportamiento anterior, de
modo que nada de lo ya medido queda invalidado: `exChronic` (agotamiento por exposición durante
el tránsito), `egress` (el efector se va, no sólo se muere, y `lifeH` vuelve a significar vida),
`feed` (recuperación basal de energía), `rearmMin` (recarga de gránulos tras la lisis),
`recruitFloor` (extravasación que no depende de CXCL9/10, sin la cual apagar la quimiocina
vaciaba el tejido en vez de enfriarlo) y `bm` (membrana basal periglandular).

### Banco de ensayos virtuales: la licencia para opinar sobre una terapia

```bash
node analysis/ensayos.mjs --seeds 8 --generations 20 --last 6 --jobs 25 --out ensayos.csv
node analysis/ensayos.mjs --ensayo cxcr4 --seeds 12
```

Es distinto de `signos.mjs`, y la diferencia importa: allí se comprueba el signo de un
**mecanismo** sobre la distribución espacial, aquí el desenlace de una **terapia** sobre la carga
tumoral. Un modelo puede tener la mecánica bien y seguir ordenando mal las terapias, que es
justo el error que haría inútil todo lo demás. La salida es un marcador: cuántos desenlaces ya
conocidos reproduce. Ese número es la licencia del modelo para opinar sobre una combinación que
nadie ha probado.

Tres de los cinco ensayos esperan que la terapia **no** funcione. No es pesimismo: son los que
discriminan, porque cualquier modelo donde la inmunidad mejora al quitarle obstáculos los falla,
y son los que la clínica ya zanjó.

**Marcador actual: 3 de 6 con 16 y con 32 semillas, sin contradicciones** (núcleo
`9246a45042b6`, `exChronic` 0.006, 20 rondas). La tabla es la corrida de 8 semillas, que daba
4/6; más abajo se explica por qué el desenlace no puede separar las combinaciones:

| ensayo | esperado | observado | |
|---|---|---|---|
| PEGPH20 (HALO-301) | sin cambio | +3% | reproduce |
| anti-PD-1 en monoterapia | sin cambio | −0.4% | reproduce |
| depletar estroma | empeora | +2%, 8/8 semillas | reproduce |
| CXCR4+PD-1 contra CXCR4 solo | mejora | −1%, 6/8 | reproduce |
| CXCR4+PD-1 contra PD-1 solo | mejora | +1%, 4/8 | **no concluyente** |
| anti-CSF1R+PD-1 contra PD-1 solo | mejora | 0%, 4/7 | **no concluyente** |

**`exChronic` se calibró contra el fracaso del anti-PD-1, y el barrido muestra que no basta.**
El banco señaló el cociente entre el agotamiento crónico y la sinapsis con PD-L1: con el valor
anterior (0.002) el anti-PD-1 solo bajaba el tumor un 5%, y las dos combinaciones con PD-1 no
eran «no concluyentes» sino **contradichas** (perdían contra PD-1 solo en 6 de 8 semillas), así
que `ensayos.mjs` salía con código 1. Recorriendo el eje con todo lo demás fijo:

| `exChronic` | marcador | contradichos | anti-PD-1 contra control | efectores funcionales en nido |
|---|---|---|---|---|
| 0.002 | 4/6 | 2 | −5% | 0.29 |
| 0.004 | 3/6 | 0 | −1% | 0.22 |
| **0.006** | **4/6** | **0** | −0.4% | 0.16 |
| 0.008 | 4/6 | 0 | −1% | 0.15 |
| 0.010 | 3/6 | 0 | −0.4% | 0.08 |

```bash
for ex in 0.002 0.004 0.006 0.008 0.010; do
  node analysis/ensayos.mjs --base exChronic=$ex --seeds 8 --generations 20 --last 6 --out data/ensayos_ex$ex.csv
done
```

0.006 es el menor valor que reproduce el fracaso clínico del anti-PD-1 sin contradecir ningún
desenlace, y deja la fracción funcional en el nido en 0.16, cerca del 0.19 de la exclusión
funcional. Pero subir el agotamiento **no crea la sinergia**: la quita del anti-PD-1 encogiendo
todos los efectos hacia cero, y a 0.010 la inmunidad queda casi inerte y se pierde también
CXCR4+PD-1 contra CXCR4. Las dos combinaciones que faltan necesitan que el acceso al nido
limite de verdad, y los dos mecanismos de acceso que mueven (retención por macrófagos y por
CXCL12) son justo los que `signos.mjs` encuentra inertes a su intensidad por omisión. El
siguiente paso es, por tanto, el barrido de `macroCapt` y de la retención por CXCL12 sobre esta
base, no más ajuste de `exChronic`.

**Ese barrido se hizo, y los dos mecanismos de acceso quedan descartados como palanca.** Sobre la
base calibrada, con el banco completo:

| configuración | semillas | marcador | combinaciones contra PD-1 solo | efectores funcionales en nido |
|---|---|---|---|---|
| `macroCapt` 0.04–0.20, `macroMin` 25 | 8 | 4/6 en las cuatro | no concluyentes | 0.15–0.16 |
| `macroCapt` 0.04–0.20, `macroMin` 90 | 8 | 3/6 en las cuatro; 1 contradicho con 0.20 | no concluyentes o contradicha | hasta 0.06 |
| `icaf` 0.75 | 8 | 5/6 | anti-CSF1R+PD-1 6/8, justo en el umbral | 0.19 |
| `icaf` 0.55 (el del preset) | 16 | **3/6** | 6/16 y 10/15 | 0.18 |
| `icaf` 0.65 | 16 | 4/6 | 6/15 y 5/16 | 0.16 |
| `icaf` 0.75 | 16 | 4/6 | 7/15 y 9/16 | 0.18 |
| `icaf` 0.85 | 16 | 4/6 | 8/16 y 7/15 | 0.17 |

```bash
node analysis/ensayos.mjs --base macroCapt=0.20,macroMin=90 --forzar --seeds 8 --generations 20 --last 6
node analysis/ensayos.mjs --base icaf=0.75 --forzar --seeds 16 --generations 20 --last 6
```

Retener más tiempo con macrófagos no abre la ventaja de la combinación: apaga la función en el
nido y termina contradiciendo un ensayo, que es la misma lección de la membrana basal (retener
frena, no excluye). El 5/6 de `icaf` 0.75 con ocho semillas **no sobrevive a dieciséis**: era la
semilla número seis cayendo del lado bueno de un efecto de −0.4%. `icaf` no es un eje puro de
CXCL12 —mueve fibroblastos de miofibroblasto a iCAF, así que también quita colágeno y TGF-β—, y
la ganancia de la retención por CXCL12 está fija en el núcleo; un eje propio para ella cambiaría
la huella del núcleo y por eso no se añadió aquí.

**Y la corrección que importa: con dieciséis semillas, el marcador de la base calibrada es 3/6,
no 4/6.** CXCR4+PD-1 contra CXCR4 solo, que con ocho semillas reproducía 6/8, queda en 10/16. Los
efectos de las combinaciones son del orden del 1% de la carga tumoral, del mismo tamaño que la
variación entre semillas, así que el banco con ocho semillas no tiene potencia para separarlos.
Antes de cualquier otro ajuste el banco necesita o bien más semillas, o bien un desenlace más
sensible que la carga tumoral media de las últimas rondas.

**Con treinta y dos semillas el marcador se confirma en 3/6, y la causa no es de potencia sino
del desenlace.** CXCR4+PD-1 contra CXCR4 solo queda en 16/32, cara o cruz; las dos combinaciones
contra PD-1 solo, en 14/31 y 20/31. Lo que lo explica es apagar la inmunidad (`immunity=0`, 16
semillas): la carga tumoral pasa de 284.7 a 289.8. **Todo el sistema inmune quita ~1.8% de la
carga**, así que ninguna inmunoterapia puede moverla más que eso. El control está en 284 de un
`cap` de 300 —el 95% de la capacidad de carga del preset—, y cerca del tope la división logística
repone casi de inmediato cada célula lisada. La lisis sí responde: el anti-PD-1 la sube de 0.31 a
0.47 por linfocito por día (+50%, medianas de 32 semillas) sin que la carga se entere.

| brazo (32 semillas, medianas) | tumor | lisis/linfocito/día | efectores funcionales en nido (cél/mm²) |
|---|---|---|---|
| control | 284.2 | 0.31 | 9.2 |
| anti-PD-1 | 282.9 | 0.47 | 21.9 |
| CXCR4 | 284.9 | 0.31 | 9.1 |
| CXCR4+PD-1 | 283.3 | 0.46 | 18.8 |
| PEGPH20 | 289.8 | 0.43 | 12.6 |
| depletar estroma | 288.6 | 0.47 | 15.4 |

```bash
node analysis/ensayos.mjs --seeds 32 --generations 20 --last 6 --out data/ensayos32.csv
node analysis/ensayos.mjs --ensayo checkpoint --base immunity=0 --forzar --seeds 16
```

Esto cambia la lectura de los tres aciertos: dos de ellos esperan «sin cambio» y se cumplen en
parte porque el desenlace no puede cambiar por vía inmune; el que sí discrimina es depletar el
estroma, que actúa por la mecánica del tumor (+2%, 26/32) y no por la inmunidad. **El banco no
tiene hoy capacidad de juzgar inmunoterapias**, y ajustar mecanismos contra él es ajustar contra
ruido. Antes de seguir hay que decidir el desenlace: medir lejos de la saturación (menos rondas,
siembra menor o `cap` mayor) o usar un observable que la inmunidad sí controle, y justificar
cuál corresponde al desenlace clínico de cada ensayo.

### Validaciones de signo: la compuerta antes de creerle nada

Cuatro experimentos publicados fijan el signo que el modelo no puede contradecir. `signos.mjs`
los corre, emite veredicto y sale con código 1 si alguno sale en contra, de modo que sirve de
compuerta antes de publicar una corrida:

```bash
node analysis/signos.mjs --seeds 8 --generations 20 --last 6 --jobs 25 --out analysis/signos.csv
node analysis/signos.mjs --prueba macrofagos --seeds 16
```

Dos decisiones de método, las dos aprendidas de errores. **Los dos brazos corren con `evolve:0`**:
un paciente no evoluciona su repertorio durante la terapia, así que dejarlo libre sobreestima la
adaptación y puede invertir el signo. La batería anterior (`analysis/validate.mjs`) comparaba
intervenciones con el repertorio libre, en contra de la regla que el propio proyecto se había
dado. Y **el veredicto exige consistencia entre semillas pareadas**, no una diferencia de medias:
si el signo no se repite, la prueba sale "no concluyente", que es una respuesta y no un fallo.

Con 8 semillas pareadas y 20 rondas, sobre el núcleo `9246a45042b6` (`analysis/signos.csv`):

| prueba | referencia | esperado | observado | veredicto |
|---|---|---|---|---|
| depletar estroma | Rhim, Özdemir 2014; Chen 2021 | el tumor no baja | 278 → 287, **8/8 semillas**; diseminación 19.8 → 26.1 | **a favor** |
| degradar matriz sola | HALO-301, *JCO* 2020 | sin beneficio | 278 → 287, **7/8 semillas** | **a favor** |
| depletar macrófagos | Peranzoni 2018 | infiltración sube | 0.664 → 0.666, 4/8 y 4/8 | no concluyente |
| bloquear CXCR4 | Feig 2013 | infiltración sube | media −2% con 3/8 subiendo | no concluyente |

Las dos que pasan son las que más importan, porque son las que el modelo podría haber
contradicho con facilidad: reproduce que **depletar el estroma empeora** —con la diseminación
un tercio mayor, que es la vía por la que se paga el confinamiento perdido— y que
**degradar la matriz sola no da beneficio**, que es el resultado de un ensayo de fase III con
492 pacientes. Ninguno de los dos se ajustó para salir así, y salen en ocho y siete de ocho semillas.

**Las dos no concluyentes enseñan por qué el criterio no es la media.** En una corrida anterior, en los
macrófagos la media subía un 9%, que leído solo diría "reproduce a Peranzoni", mientras el signo
por semilla se partía 4 y 4: ese 9% lo cargaban dos o tres semillas; con el núcleo actual la
media ya no se mueve y el signo sigue partido. En CXCR4 la media baja un 2% con las diferencias
por semilla entre −0.13 y +0.12. En los dos casos el signo por semilla no se sostiene, que
es la firma de un efecto de varianza alta y dependiente de la semilla. Por eso el
arnés imprime las diferencias pareadas una por una y avisa cuando la media se mueve sin que el
signo acompañe. Los dos mecanismos están implementados pero son **inertes a su intensidad por
omisión**: no hay nada que afirmar sobre ellos hasta el barrido, donde `macroCapt` se explora
hasta 0.20.

`--out fichero.csv` guarda una fila por prueba, brazo y semilla con la huella del núcleo, de
modo que el veredicto se puede rehacer sin volver a correr.

### Por qué el modelo todavía no excluye: cuatro barridos y un resultado negativo

`calibrar.mjs` acepta `--eje nombre=v1,v2,v3` con `--fijar k=v,...` para recorrer un solo eje
dejando los demás quietos. Responde una pregunta distinta de la del barrido completo —«¿puede
este eje por sí solo llevar el observable hasta el blanco?»— y cuesta minutos en vez de horas.
Con 91 réplicas repartidas en cuatro ejes:

| eje recorrido | rango | efecto sobre `til_frac_tumor` | efecto sobre la densidad intranido |
|---|---|---|---|
| `separaUm` (ancho del estroma) | 20 → 180 µm | **ninguno** (0.65–0.70, sin monotonía) | 568 → 419 |
| `lifeH` (vida del efector) | ∞ → 3 h | 0.63 → 0.52, rangos solapados | **433 → 63**, rangos disjuntos |
| `recruit` (influjo) | 0.022 → 0.0015 | ninguno (empeora a 0.91) | **490 → 45** |
| `bm` (membrana basal) | 0 → 0.95 | ninguno (0.63 → 0.71) | ninguno |

**El hallazgo accionable es el influjo.** Con una vida del efector plausible (48 h), bajar
`recruit` de 0.022 a 0.006 deja la densidad intratumoral en 88 [72, 95] células/mm², dentro de
la banda humana de 10–91. El valor por omisión daba ~490, doce veces la cifra medida. Antes de
eso, la única forma de acertar la densidad era acortar la vida del efector a 3 h, que es
implausible para un linfocito en tejido: **el modelo estaba compensando con muerte un caudal de
entrada mal puesto**. Por eso `recruit` entra ahora al barrido: calibrar la barrera sin calibrar
el influjo acierta el número por la razón equivocada.

**El resultado negativo es más informativo.** En las 91 réplicas —barriendo ancho del estroma,
vida del efector, reclutamiento, macrófagos y membrana basal— la fracción de linfocitos que
cruza el estroma y toca una célula tumoral **nunca bajó de 0.71, con mediana 0.986**. El estroma
no es barrera en ninguna condición probada, y ninguna hipótesis sobrevivió:

- La mía, que el eje dominante era la separación entre glándulas, **es falsa**: ensanchar la
  banda de 20 a 180 µm no cambia nada. El linfocito la cruza igual.
- La membrana basal periglandular tampoco. Y su fracaso explica el de todas las demás: con
  ~2300 pasos por ronda y 8640 en una vida de 48 h, el linfocito **reintenta el cruce sin
  límite**, así que una compuerta probabilística por intento no excluye a nadie —sólo retrasa.
  Eso vale igual para el amortiguamiento de la matriz, la captura por macrófagos y la retención
  por CXCL12: todas frenan, ninguna impide.

De ahí sale la prescripción, que es la hipótesis de estado estacionario tomada en serio: **la
exclusión pide que el costo de cruzar sea comparable al presupuesto de tiempo del efector**, no
que la barrera sea densa. En la práctica, que cada intento de cruce consuma energía, que los
intentos estén acotados, o que el presupuesto sea corto. El tanteo de la interacción
(`bm` × `lifeH`) apunta en esa dirección —con 6 h de vida la membrana sí baja la fracción de
0.651 a 0.588— pero con cuatro semillas eso está dentro del ruido y no se afirma.

`bm` queda en 0 por omisión, así que nada de esto cambia el comportamiento del modelo: es un
mecanismo disponible para el barrido, no una decisión tomada.

**Qué queda invalidado.** Esto cambia la mecánica del tumor y la geometría del tejido, así que
todo resultado cuantitativo anterior a este cambio —las tablas de inmunoedición mecánica, el
diagrama de fases, el contraste frío/caliente entre microambientes y las cifras de densidad por
compartimento— está medido sobre otro modelo y hay que rehacerlo. La huella del núcleo en la
primera columna de cada salida lo delata, y `calibrar_score.py` se niega a mezclar dos huellas.

Una consecuencia que conviene no esconder: con la arquitectura glandular la tasa de lisis del
preset de PDAC cae a 1.83 por linfocito por día, por debajo del rango medido in vivo de 2–16
(Halle 2016). Los microambientes permisivos siguen dentro (melanoma 6.9, mama triple negativo
4.0), que es donde se hizo esa medición. Que matar cueste más en un estroma que fragmenta el
epitelio y aleja al efector de su blanco es una predicción del modelo, no un umbral que haya que
ensanchar: la invariante 6 exige el rango donde aplica la medición y reporta el PDAC sin
afirmarlo.

### El controlador neuronal: resultado negativo

Una caminata persistente con sesgo quimiotáctico, con sólo dos parámetros evolucionados
(ganancia y persistencia), **supera con claridad** a la red recurrente de 365 pesos en el
preset de PDAC, y la brecha no se cierra en 40 generaciones:

| generación | caminata, lisis/d | red, lisis/d |
|---|---|---|
| 5  | 9.49 | 0.49 |
| 20 | 8.84 | 2.19 |
| 39 | 5.95 | 1.23 |

Dos advertencias sobre cómo se llegó a esa tabla. Las dos primeras versiones del control nulo
estaban rotas a favor de la red: una no se arrestaba al contactar (daba exactamente 0 lisis) y
otra giraba usando el gradiente frente-atrás, que no indica hacia dónde girar. El resultado sólo
apareció al corregir el control. Cualquier comparación método contra método necesita que el
control esté tan cuidado como el método que se quiere defender.

La lectura razonable es que, con este presupuesto evolutivo y esta función de aptitud, el
espacio de 365 pesos no se explora lo suficiente, mientras que la política simple arranca cerca
del óptimo. Antes de afirmar nada sobre neuroevolución habría que sembrar la población
imitando la caminata y dejar que la evolución la refine, o reducir el espacio de búsqueda.
Mientras tanto, la contribución defendible de este modelo es la mecanobiología medida, la
dualidad del estroma y la coevolución inmunoedición–memoria, no el controlador neuronal.

```bash
node analysis/policy_contest.mjs --seeds 6 --generations 22
```

### Experimentos incluidos

```bash
# ¿de qué canal sensorial depende que encuentren al tumor?
node analysis/ablation.mjs data/champions.jsonl --seeds 6

# ¿la memoria sirve, y el escape antigénico la anula?
node analysis/rechallenge.mjs --seeds 8 --prime 18 --challenge 1 --ag-loss 0

# tamizaje de sensibilidad (Morris) y luego Sobol en el cluster
python3 analysis/sensitivity.py screen --replicates 10 --generations 15 --jobs 8
python3 analysis/sensitivity.py sobol  --samples 256 --generations 20 --jobs 32

# ¿cuánto del efecto es memoria y cuánto es sólo conservar clones probados?
node sim/run.mjs --preset pdac --sweep memory=0,1 --seeds 8 --generations 45 \
  --out data/memoria_onoff.csv
```

`rechallenge.mjs` mide **sólo la primera ronda** del re-desafío con `--challenge 1`, porque la
memoria se re-forma al cerrar cada ronda y a partir de ahí ya no se está midiendo la memoria
cebada. Y separa la persistencia clonal (los clones de memoria son genomas probados, mejores
que el promedio por sí solos) de la ventaja secundaria, con el brazo `memBonus=0`.

Cada réplica es determinista dada su semilla, así que una corrida se reproduce exactamente
con la misma línea de comandos.

### Cómo se resuelve la ambigüedad del modelo

El modelo produce el signo que uno quiera para la respuesta a depletar el estroma, porque ese
signo depende del balance entre dos cantidades que hoy nadie fijó: la **eficacia lítica del
efector** y la **propensión del tumor a diseminarse** al soltarse el confinamiento. Mientras
ambas sean libres, afirmar un signo es elegirlo.

La salida no es insistir con más mecanismos sino mapear la frontera, de modo que la pregunta
deje de ser "qué dice el modelo" y pase a ser "mide estos dos números y lee de qué lado caes".
Eso es lo que hace `analysis/phase.mjs`, sobre los parámetros `immunity` e `invRate`.

```bash
node analysis/phase.mjs --nx 4 --ny 4 --seeds 2 --generations 9
sbatch cluster/fases.sbatch                       # 12 filas × 12 columnas × 12 semillas
bash  cluster/merge_fases.sh analysis analysis/fases.csv
python3 analysis/phase_plot.py analysis/fases.csv --outdir analysis/figs
```

La salida está en formato largo, una fila por celda y semilla, con la huella del núcleo que la
produjo en la primera columna, de modo que no se puedan mezclar resultados de dos versiones del
modelo sin que se note. `phase_plot.py` raya las celdas cuyo signo no excluye al cero con las
semillas disponibles: ahí el modelo no afirma nada, y decirlo es parte del resultado.

Un mapa grueso (4 × 4 celdas, 2 semillas) ya muestra que depletar empeora en 12 de 16 celdas y
que el gradiente más claro corre a lo largo de la eficacia efectora: con efectores potentes
depletar siempre empeora, con efectores débiles tiende a ayudar. Con 2 semillas por celda, las
celdas individuales no son confiables; la frontera sólo queda definida con el barrido del
cluster.

Los dos números del plano son medibles en una plataforma de cultivo con matriz de densidad
controlada: la eficacia lítica por co-cultivo y la propensión invasiva por ensayo de invasión
al variar el confinamiento.

### En el servidor

El servidor de trabajo no tiene gestor de colas, así que no hay nada que encolar: un solo
proceso reparte el trabajo entre los núcleos disponibles.

```bash
nohup bash cluster/correr.sh fases 25  > logs/fases.log 2>&1 &
nohup bash cluster/correr.sh sobol 25  > logs/sobol.log 2>&1 &
tail -f logs/fases.log
```

El script corre primero las invariantes del núcleo y **no arranca si fallan**. Todas las
corridas escriben incrementalmente y aceptan `--resume`, así que se pueden interrumpir sin
perder trabajo.

Modos: `mecanismos`, `fases`, `sobol`, `barrido`, `calibrar`, `signos` y `ensayos`. El segundo
argumento es el número de hilos, con un tope de 25 que el script hace cumplir porque el servidor
es compartido. Los scripts de SLURM de la versión anterior se retiraron con el cambio de
servidor.

## Salida

`sim/run.mjs` escribe un CSV ordenado, una fila por generación por réplica: identificación
(`preset`, `replicate`, `seed`, `gen`), resultado de la ronda (`tumor`, `kills`,
`healthy_kills`, `exhausted_dead`, `cleared`, `relapse`, `fitness_best`, `fitness_mean`),
genes promedio de la población (`gene_tcr`, `gene_pd1`, `gene_mmp`, `gene_ifng`), fenotipo
del tumor superviviente (`frac_mhc_loss`, `frac_antigen_loss`, `pdl1_surface`,
`pdl1_setpoint`, `mhc_mean`) y una columna por parámetro barrido.

`analysis/analyze.py` promedia las últimas generaciones de cada réplica, resume entre
semillas con mediana e intervalo bootstrap, y dibuja la estrategia evolucionada contra
cada parámetro, las trayectorias y la ruta de escape fijada por condición.

## Editar el modelo

El modelo vive en `web/index.html`. Después de tocarlo:

```bash
python3 tools/extract-core.py        # regenera sim/core.mjs
node -e 'import("./sim/core.mjs").then(m=>{
  const a=m.runReplicate({seed:7,generations:3}), b=m.runReplicate({seed:7,generations:3});
  console.log("determinista:", JSON.stringify(a.hist)===JSON.stringify(b.hist));})'
```

El extractor falla si el núcleo quedó con referencias al DOM, y la segunda línea comprueba
que la semilla sigue fijando la corrida.
