# Métodos y resultados: 21 genes × 33 taxones

Este documento describe cómo se construyó y analizó la matriz y da los resultados con su valor final. El resumen está en el [`README.md`](README.md).

El **análisis anterior** al que se hace referencia es el estudio previo de estos 21 genes con 14 especies (7 camélidos,
*Bos taurus*, *Capra*, *Ovis*, *Sus scrofa*, *Tursiops*, *Homo* y *Mus*). Después se amplió a 23 especies con más
bóvidos. De él vienen las secuencias de partida de esos taxones y las listas de cambios «de linaje» que aquí se
revisan. No forma parte de este repositorio.

## Abreviaturas

| Abreviatura | Significado |
|---|---|
| NP_ / XP_ | Proteínas de RefSeq: NP_ curadas (a menudo de cDNA antiguos), XP_ modelos automáticos de anotación |
| T1 | Árbol de especies fijo para la selección y la reconstrucción ancestral: el concatenado de máxima verosimilitud |
| UFBoot | Soporte de rama por bootstrap ultrarrápido de IQ-TREE (0-100) |
| gCF / sCF | Porcentaje de árboles de gen / de sitios que apoyan una rama (factores de concordancia) |
| ω | Cociente dN/dS: < 1 restricción, ≈ 1 sin restricción, > 1 selección positiva |
| Modelo de rama | codeml: ω propio en las troncales de Camelidae y de Bovidae frente al resto |
| CmC / M2a_rel | Modelo C de clados de codeml (una clase de sitios con ω distinto en Camelidae, Bovidae y el resto) frente a su nula M2a_rel. Detecta divergencia de ω entre grupos, no selección positiva |
| RELAX, k | Prueba de HyPhy: k < 1 relajación de la selección en el grupo de prueba respecto del de referencia; k > 1, intensificación |
| LRT | Estadístico de razón de verosimilitudes |
| q | p corregido por Benjamini-Hochberg sobre los 21 genes |
| ASR / PP | Reconstrucción de secuencias ancestrales / probabilidad posterior del estado reconstruido |
| B1 | Copia de *ACTL9* del caballo usada en la matriz (LOC100064420) |

## 1. Taxones

| Grupo | Taxones | Origen de las secuencias |
|---|---|---|
| Análisis anterior (14) | *Homo*, *Mus*, *Sus scrofa*, *Bos taurus*, *Capra*, *Ovis*, *Tursiops*, *Camelus ferus*, *C. bactrianus*, *C. dromedarius*, *Vicugna pacos*, *V. vicugna*, *Lama guanicoe*, *L. glama* | Análisis anterior, contrastadas aquí con su genoma |
| Bóvidos (5) | *Bos indicus*, *B. grunniens*, *Bubalus bubalis*, *Bison bison*, *B. bonasus* | Ampliación a 23 especies |
| Cetartiodactyla nuevos (8) | *Phacochoerus africanus*, *Hippopotamus amphibius*, *Delphinapterus leucas*, *Balaenoptera musculus*, *Cervus elaphus*, *Odocoileus virginianus*, *Giraffa tippelskirchi*, *Moschus berezovskii* | RefSeq |
| Grupos externos (6) | *Equus caballus*, *Ceratotherium simum*, *Canis lupus familiaris*, *Felis catus*, *Manis javanica*, *Myotis myotis* | RefSeq |

- La matriz tiene 21 × 33 secuencias menos una: *ACTL9* del rinoceronte, cuyas copias son todas pseudogenes
  (sección 10).
- Se eligió la beluga y no la orca para que Odontoceti no quede representado solo por Delphinidae (*Tursiops*).
- La procedencia de cada secuencia está en `seleccion/procedencia_33.csv`.

## 2. Guiones

Están en `scripts/`, numerados en orden de ejecución; las rutas se resuelven en `comun.py`. Los `.py` usan solo la
biblioteca estándar de Python; los `*_wsl.sh` corren en Linux (WSL2).

| Guion | Qué hace | Salida |
|---|---|---|
| `a01_descargar.py` | Ortólogos y paquetes de proteína, CDS y locus de NCBI Datasets (API REST v2) | `datos_ncbi/` |
| `a02_emparejar.py` | Empareja proteína y CDS por traducción exacta | `seleccion/isoformas.json` |
| `a03_base.py` | Base fija de los 19 taxones de partida | `base/` |
| `a04_elegir_isoforma.py` + `_wsl.sh` | Isoforma de cada taxón nuevo por coste de huecos frente a la base (MAFFT) | `seleccion/seleccion_isoformas.csv` |
| `a05_locus.py` + `_wsl.sh`, `encadenar.py` | Contraste de cada secuencia con el locus de su gen: miniprot y encadenado exacto del CDS | `locus/` |
| `a05b_perro.py` | Modelos del perro frente a los 5 ensamblajes de su anotación | `locus/perro_cinco_ensamblajes.csv` |
| `a06_regiones.py`, `a07_leer_reconstruccion.py` | Reconstrucción con miniprot de genes sin anotación | `reconstruccion/` |
| `a08_ensamblar.py`, `a08b_sus_residuos.py` | Matriz con las correcciones; residuos de *Sus* frente al resto | `final/`, `seleccion/` |
| `a09_alinear.py` + `_wsl.sh` | MAFFT L-INS-i, hilado de codones, filtro de ocupación y barrido de tramos aberrantes | `alineamientos/` |
| `a10_marcos.py` | Comprueba si los tramos marcados están en otro marco de lectura y los enmascara | `alineamientos/tramos_marco.csv` |
| `a11_arboles_wsl.sh` | IQ-TREE: 21 árboles de gen, concatenado por particiones, gCF y sCF | `arboles/` |
| `a12_clados.py`, `a13_concordancia.py` | Clados conocidos en cada árbol de gen; soportes por nodo | `arboles/` |
| `a14_colapsar.py` + `a14_contrastes_wsl.sh`, `a15_comparar_topologias.py`, `a16_candidatas.py` + `a16_pruebas_wsl.sh`, `a16b_resumen.py` | ASTRAL, wASTRAL, concatenado sin ITPR, comparación de topologías y prueba AU | `arboles/contrastes/` |
| `a17_preparar_seleccion.py` + `a17_piloto_wsl.sh` | Entradas, árboles marcados, archivos de control y cola de ejecución de codeml y RELAX | `piloto_seleccion/` |
| `a18_resumir_piloto.py` | LRT, q, k de RELAX y convergencia de las réplicas | `piloto_seleccion/resultados/` |
| `a19_preparar_completo.py` + `_wsl.sh` | Réplicas adicionales de CmC y M2a_rel y RELAX de los genes restantes | `piloto_seleccion/` |
| `a20_sitios.py [genes]` | Aporte de cada codón a CmC y a RELAX, controles de calidad y de linaje | `piloto_seleccion/resultados/sitios/` |
| `a21`-`a23` | Pruebas de sensibilidad de *STIM1* y *WEE2* (sin alpaca, RELAX dentro de los rumiantes, aBSREL, rama-sitio) | `piloto_seleccion/sensibilidad/`, `resultados/sensibilidad/` |
| `a24_camelidos_genoma.py` + `_wsl.sh` | Contraste con su genoma de las 147 secuencias de camélidos | `locus_camelidos/` |
| `a25_huecos_genoma.py` | *WBP2NL* del yak y *ACTL9* del caballo frente al genoma | `huecos/` |
| `a26_sustituciones_linaje.py` + `a26_asr_wsl.sh` | Sustituciones de linaje con criterio estricto y con ASR; dominios de UniProt | `sustituciones/` |
| `a27_actl9_copias.py` | Copias de *ACTL9* en *Equus* | `huecos/copias/` |
| `a28_actl9_rnaseq.py` + `_wsl.sh` | Expresión de esas copias en RNA-seq de testículo de caballo | `huecos/rnaseq/` |
| `a29_auditoria_copias.py` + `_wsl.sh`, `a29_cds_copias.py`, `a29_rinoceronte.py` + `_wsl.sh` | Búsqueda de copias en los 21 genes × 33 taxones; *ACTL9* del rinoceronte | `auditoria/` |
| `a30_actl9_rinoceronte_negro.py` + `_wsl.sh`, `a30b_actl9_toga_rinocerontes.py` + `_wsl.sh` | *ACTL9* en el rinoceronte negro, en TOGA y en el tapir | `auditoria/actl9_perisodactilos/` |
| `a30c_actl9_instalar.py` | Instala B1 del caballo en *ACTL9* y saca al rinoceronte | `final/`, `huecos/actl9_B1/` |
| `a31_genoma_restantes.py` | Contraste con su genoma de las 210 secuencias restantes | `locus_restantes/` |
| `a32_repeticiones.py` + `_wsl.sh` | Repetición de árboles, selección y a26 de los 6 genes corregidos | `piloto_seleccion/resultados/a32_antes_despues.csv` |
| `a33_wbp2nl_ppxy.py` + `_wsl.sh` | Motivo PPxY de *WBP2NL*; marco de lectura del gato y del facóquero | `auditoria/wbp2nl_ppxy/` |
| `a34_wbp2_ppxy.py` + `_wsl.sh` | Motivo PPxY del parálogo *WBP2* | `auditoria/wbp2_ppxy/` |

## 3. Datos e isoformas

- **Descarga.** Ortólogos de NCBI desde el GeneID de *Bos taurus*. *ORAI1* (sin grupo de ortólogos para *Bos*),
  *STIMATE* de ciervo y perro y varios genes LOC se buscaron por símbolo o nombre (anotados en `a01`). Proteína y CDS
  se emparejan por traducción exacta.
- **Isoforma.** En cada taxón nuevo se elige la isoforma con menor coste de huecos frente a los 19 taxones de partida
  (MAFFT `--auto`); en caso de empate, NP_ antes que XP_ y luego la más larga.

## 4. Contraste de cada secuencia con su genoma

Las bases de datos públicas tienen errores que imitan cambios de linaje, sobre todo residuos que solo tiene una
especie. Por eso cada secuencia se contrastó con el genoma de su especie:
- **Modelos de RefSeq:** miniprot (estructura de exones) y encadenado exacto del CDS sobre el locus de su gen, base a
  base. Coincide si no queda ninguna diferencia.
- **Taxones sin anotación** (vicuña, guanaco, llama, bisontes): blastn o miniprot sobre su ensamblaje; se comprueba que
  el CDS se encadene sin diferencias en el bloque ortólogo y no en una retrocopia.

| Grupo | Secuencias | Coinciden | Guion |
|---|---|---|---|
| Taxones nuevos y *Sus scrofa* | 332 | 300 | `a05` |
| Camélidos | 147 | 141 | `a24` |
| *Homo*, *Mus*, *Capra*, *Ovis*, *Tursiops* y 5 bóvidos | 210 | 208 | `a31` |

*Bos taurus* se había corregido antes contra su genoma: 8 genes con NP_ de cDNA antiguos, 26 residuos.

**Tipos de error encontrados y corrección** (solo en la matriz de este trabajo; detalle en `seleccion/correcciones_*.csv`):

| Tipo | Casos | Corrección |
|---|---|---|
| NP_ de cDNA antiguos con bases ajenas al genoma | *Sus scrofa*: 7 de 11 NP_ (*ATP2B1* D33E, V34L; *PLCZ1* Q34R, P81S, D137Y, N184D, L254P; *STIM1* P400S). 7 de los 8 residuos no los tiene ningún otro taxón. Gato *ATP2A2* (K435E, F437V); caballo y perro, solo sinónimas; *CDK1* de *Ovis*, 2 sinónimas | Se instalan las bases del genoma |
| XP_ que RefSeq modificó para compensar un indel del ensamblaje | 7 en taxones nuevos (*ACTL9* rinoceronte, *CCNB1* y *CDC20* facóquero, *FBXO43* gato y pangolín, *ITPR1* rorcual, *ORAI1* hipopótamo); *C. ferus* *CCNB1*, *PLK1*, *ATP2A2*; *FBXO43* de *Capra*. En *CCNB1* de *C. ferus* deja un residuo falso (A31) | Se enmascaran el codón y sus dos vecinos (NNN); no se inventan bases |
| Exones restituidos con error en el análisis anterior | *PLCZ1* de *C. ferus* y *C. dromedarius*: falta el codón Val360 del genoma; *WBP2NL* de *C. ferus*: se salta una base | Val360 instalado; la base, enmascarada |
| Modelo que lee a través de su parada | *WBP2NL* del yak (X en el residuo 314, TAG en el genoma) | Se usan los 313 residuos anteriores |
| Mosaico de ensamblajes | Perro: 18 de 21 modelos coinciden con alguno de los 5 ensamblajes de su anotación. *ATP2A2* y *ATP2B1* (NP_) y *MARCKS* (indel en marco en la repetición de alaninas) toman la versión de UU_Cfam_GSD_1.0 | Bases de ese ensamblaje |
| Genes sin anotar | *FBXO43* del caballo (intacto, 672 aa, dentro del intervalo anotado de *RGS22*); *ACTL7A* del rinoceronte (448 aa) | Reconstrucción desde el genoma |
| Copia equivocada | *ACTL9* del caballo y del rinoceronte | Sección 10 |

- Las correcciones ocupan columnas que ya existían, así que se aplicaron sin realinear; el hilado y el filtro
  reproducen los mismos filtrados.
- **Retrocopias y copias:** `a29` buscó en NCBI todas las copias, LOC y pseudogenes de cada gen en las 30 especies
  anotadas. La matriz lleva el gen original, con sus exones, en todos los casos salvo *ACTL9* de los perisodáctilos.
  *CALM1* coincide con su gen y no con *CALM2* ni *CALM3*, que dan la misma proteína. Los taxones sin anotación tienen
  una identidad de nucleótidos ≥ 0.995 con su pariente.
- **Artefactos resueltos en `encadenar.py`:** el primer exón codificante de *CALM1* es solo «ATG»; el primer intrón de
  *PLCZ1* es de tipo U12 (AT-AC); límites de exón ambiguos (…AG|G…).

## 5. Alineamiento

- MAFFT 7.526 L-INS-i sobre proteína, hilado de codones verificado y filtro de ocupación (columnas con datos en al
  menos ⌈n · 12/14⌉ taxones: 29 de 33). Quedan **17 380 codones** (`alineamientos/resumen_alineamientos.csv`).
- El barrido de tramos aberrantes marca 15 pares gen × taxón (7 de *Mus*, la rama más larga). `a10` traduce cada tramo
  en los tres marcos:
  - **El extremo C de *WBP2NL* del gato y del facóquero** está leído en otro marco que en el resto de mamíferos. Se
    enmascara en los filtrados (versiones sin enmascarar en `*.filt.sin_enmascarar.fasta`). Su genoma codifica también
    el marco normal (sección 9).
  - El resto está en el marco correcto: es divergencia real y se conserva.
- ***ATP2A2* mezcla dos isoformas:** SERCA2b (1042 aa; 1044 en el ratón) en 26 taxones y SERCA2a (997 aa) en 7 (*Bos indicus*,
  *Bubalus*, *Odocoileus*, perro, gato, pangolín y *Myotis*), las únicas que tienen en RefSeq. Comparten los residuos
  1-993; las columnas 996-997 del filtrado alinean el final propio de SERCA2a con residuos de SERCA2b y no son
  homólogas. Produce un falso positivo en la selección (sección 7). En los demás genes no pasa: o las longitudes son
  homogéneas o las colas quedan fuera del filtro.

## 6. Árbol de especies

**Árboles de gen** (IQ-TREE 3.1.4, ModelFinder, 1000 UFBoot). Clados conocidos recuperados (`arboles/clados_resumen.csv`):

| Clado | Genes | Clado | Genes |
|---|---|---|---|
| Camelidae | 21/21 | Cetacea | 20/21 |
| Suina | 21/21 | Cetartiodactyla | 18/21 |
| Ruminantia | 21/21 | Laurasiatheria | 18/21 |
| Cervidae | 21/21 | Artiofabula | 14/21 |
| Lamini | 20/21 | Ferae | 11/21 |

Fallan los nodos profundos y cortos en genes cortos (*CALM1*, *CDK1*).

**Concatenado por particiones (T1; lnL −249 342.5).** Camelidae es hermano del resto de Artiodactyla; Suina;
Whippomorpha + Ruminantia; *Moschus* + Bovidae; Perissodactyla + Ferae (UFBoot 54); *Myotis* hermano de
Cetartiodactyla (UFBoot 74). Concordancia (`arboles/concordancia_nodos.csv`):

| Nodo | UFBoot | gCF | sCF |
|---|---|---|---|
| Camelidae | 100 | 100 | 95.1 |
| Lamini | 100 | 95.2 | 93.4 |
| Alpaca + *Lama* | 98 | **47.6** | 60.2 |
| Suina | 100 | 100 | 96.5 |
| Ruminantia | 100 | 100 | 88.9 |
| Bovidae | 100 | 85.7 | 56.4 |
| Whippomorpha | 100 | 71.4 | 41.1 |
| Artiofabula | 100 | 66.7 | **37.0** |
| Cetartiodactyla | 100 | 85.7 | **44.2** |
| Laurasiatheria | 100 | 85.7 | 50.4 |
| Perissodactyla + Ferae | 54 | 19.0 | 31.0 |

Los nodos que polarizan la troncal camélida son cortos y discordantes en sitios (sCF 37-44): es la diversificación
rápida de Cetartiodactyla.

**Contrastes** (`arboles/contrastes/`). Los ITPR1-3 aportan el 46 % de los codones, así que se comparó T1 con ASTRAL
(árboles de gen, también con las ramas de UFBoot ≤ 10 colapsadas), wASTRAL y un concatenado sin ITPR:
- **Todo Cetartiodactyla es idéntico en los cinco árboles.** Solo cambia la posición de *Myotis* respecto de
  Cetartiodactyla (CET), Perissodactyla + Ferae (ZOO), Perissodactyla (PER) y Ferae (FER).

| Topología | Prueba AU, 21 genes (ΔlnL) | Prueba AU sin ITPR (ΔlnL) | Cuartetos ASTRAL |
|---|---|---|---|
| T1 concatenado: ((CET, *Myotis*), ZOO) | **1** (0) | 0.086 (15.8) | 0.94403 |
| ASTRAL: (CET, (ZOO, *Myotis*)) | 0.236 (10.4) | 0.244 (6.5) | **0.94424** |
| Concatenado sin ITPR: (CET, (PER, (FER, *Myotis*))) | 0.317 (9.2) | **1** (0) | 0.94416 |
| Foley et al. 2023: (*Myotis*, (CET, ZOO)) | 0.075 (13.9) | **0.025** (18.0) | 0.94331 |

- Estos genes no resuelven la posición de *Myotis*, en la «zona anómala» de Laurasiatheria (Doronina et al. 2017), y
  no hace falta: las troncales de Camelidae y Bovidae son iguales en todas las topologías. La selección usa T1 y repite
  el modelo de rama con la topología de Foley et al. (T4) como sensibilidad.
- **Lamini:** alpaca + *Lama* sale en los cinco árboles, con apoyo moderado (gCF 47.6; cuartetos 0.50 / 0.10 / 0.40).
  La alpaca desciende de la vicuña (Kadwell et al. 2001), pero su genoma lleva introgresión de llama (Pallotti et al.
  2023): el nodo refleja probablemente esa introgresión. Los cambios en las ramas internas de Lamini son los más
  expuestos a hemiplasia.
- Estos contrastes se hicieron con los árboles de gen anteriores a la corrección de 6 genes (sección 4); el
  concatenado repetido después conserva la topología de T1.

## 7. Selección natural

**Diseño** (`a17`, `a19`). Árbol fijo T1; codeml (PAML 4.10.10) y RELAX (HyPhy 2.5.103).
- codeml, por gen: M0; modelo de rama (troncales de Camelidae y Bovidae), 2 réplicas, y con T4 como sensibilidad;
  CmC y M2a_rel con 5 réplicas cada uno (ω inicial distinto). Se usa la réplica de mejor lnL. LRT con 2 g. l.
- RELAX: Camelidae como prueba, Bovidae como referencia; `--multiple-hits Double+Triple`, `--srv Yes`, 20 puntos de
  inicio. *MARCKS* necesitó `TOLERATE_NUMERICAL_ERRORS=1`.
- Las entradas llevan su sha256 (`piloto_seleccion/entradas/sha256.txt`). Las tablas completas de los 21 genes están
  en `piloto_seleccion/resultados/RESUMEN.md`.
- Los 6 genes corregidos después (*ACTL9*, *CCNB1*, *PLK1*, *PLCZ1*, *WBP2NL*, *CDK1*) se repitieron con la matriz
  corregida (`a32`); `a32_antes_despues.csv` compara los valores. *ATP2A2* no se repitió tras enmascarar 6 codones de
  *C. ferus*; esos codones aportan 0.05 a su LRT.

**Resultados.**
- **Modelo de rama:** ningún gen pasa q < 0.05 (el p más bajo, *WEE2*: 0.0096, q = 0.20). Las troncales tienen pocas
  sustituciones, y valores como ω = 0.0001 o 999 son estimaciones en el borde.
- **CmC frente a M2a_rel:** 4 genes con q = 0.016.

  | Gen | LRT | ω de la clase divergente: fondo / Camelidae / Bovidae | Sitios en la clase | Réplicas en el óptimo (CmC, M2a_rel) |
  |---|---|---|---|---|
  | *STIM1* | 11.8 | 0.36 / **1.16** / 0.04 | 10 % | 4/5, 5/5 |
  | *CDC20* | 12.6 | 0.16 / 0.17 / 0.0001 | 28 % | 3/5, 4/5 |
  | *WEE2* | 14.3 | 0.29 / 0.07 / 0.46 | 44 % | 3/5, 3/5 |
  | *ATP2A2* | 11.6 | 3.3 / 1.1 / 19.3 | 0.2 % | 3/5, 2/5 |

- **RELAX:** *WEE2* k = 3.12 (q = 0.0003) y *STIM1* k = 0.45 (q = 0.003). Los demás, q ≥ 0.12.
- **Convergencia:** 38 de los 42 modelos CmC y M2a_rel tienen al menos 2 réplicas en la mejor lnL. En 4 CmC solo una
  (*ACTL7A*, *ACTL9*, *ITPR3*, *MARCKS*); ninguno es significativo, y un CmC mal optimizado hace la prueba conservadora.
- **Sensibilidad a la topología:** con T4, el ω de la troncal de Camelidae cambia menos de 0.006 en todos los genes.

**Revisión por sitio** (`a20`; `piloto_seleccion/resultados/sitios/`). Para cada codón se calcula su aporte al LRT de
CmC (lnL por sitio) y a RELAX, y se cruzan con los controles de alineamiento, las correcciones y el linaje del cambio.
Ningún camélido ni bóvido muestra en *STIM1* o *WEE2* la huella de error de cDNA (exceso de cambios exclusivos).
- ***STIM1*: frágil.** Los dos sitios que más pesan (441 N→S y 604 S→T) los tienen solo la alpaca y la llama, el
  patrón de la introgresión; sin ellos, el LRT baja a 5.2 (p ≈ 0.07). El resto son cambios en la troncal camélida
  (23 L→F, 43 A→E, 52 P→L, 101 V→A, 525 M→T, 529 Q→L, 558 I→M, 600 P→L, 608 H→T). Los bóvidos casi no cambian
  *STIM1* (aminoácido / sinónimas por par 0.06, frente a 0.40 en camélidos).
- ***WEE2*: difusa y producida por los bóvidos.** 116 sitios aportan más de 0.1. Por par, los bóvidos tienen un
  cociente aminoácido / sinónimas de 1.67 frente a 0.26 en camélidos, con cambios repartidos por varios linajes.
- ***CDC20*: difusa y sólida.** 74 sitios aportan más de 0.1; sin los dos principales, el LRT sigue en 11.25
  (p ≈ 0.004). Refleja restricción más fuerte en Bovidae. RELAX (k = 0.26, q = 0.22) se apoya en 4 sitios con cambios
  de los camélidos: 487 N (S en el resto), 233 S, 409 S y 39 V en *Camelus*.
- ***ATP2A2*: artefacto.** El codón 997, no homólogo entre isoformas (sección 5), aporta 11.66 de un LRT de 11.59;
  sin él queda −0.07 y sin los dos sitios que más aportan (997 y 852), −0.17 (restas directas, sin reoptimizar). No se corrigió: queda documentado como falso positivo. Para corregirlo bastaría enmascarar los
  residuos 994-997 de SERCA2a en los 7 taxones y repetir *ATP2A2*.

**Pruebas de sensibilidad** (`a21`-`a23`; `piloto_seleccion/resultados/sensibilidad/SENSIBILIDAD.md`).
- ***STIM1* sin la alpaca:** CmC sigue significativo (LRT 8.47, p = 0.015) y RELAX también (k = 0.50, p = 0.0009),
  pero el ω de Camelidae en la clase divergente baja de 1.16 a 0.65. Queda una restricción algo más relajada en
  camélidos que en bóvidos, sin apoyo para selección positiva.
- ***WEE2* con Bovidae como prueba frente a los demás rumiantes:** RELAX k = 0.46 (p = 0.014): la relajación está en
  Bovidae. aBSREL marca solo la troncal de Bovidae (7 cambios no sinónimos y ninguno sinónimo; LRT 40.4), pero el
  modelo A de rama-sitio de codeml no lo confirma (LRT 1.48, p = 0.22). Con 7 cambios, que ninguno sea sinónimo
  puede ser azar.

**Lectura de conjunto.** Ninguna señal indica selección positiva en los camélidos: *STIM1* muestra una relajación
moderada en camélidos, *WEE2* una relajación en Bovidae, *CDC20* más restricción en Bovidae y *ATP2A2* es un
artefacto. Son las mismas secuencias analizadas con dos modelos, así que la coincidencia entre CmC y RELAX no
equivale a dos pruebas independientes, y los q corrigen solo dentro de estos 21 genes elegidos de antemano.

## 8. Sustituciones de linaje

`a26`; salidas en `sustituciones/` (`sustituciones_33.csv`, `seguimiento_23_a_33.csv`, `asr/`, `uniprot/`).
- **Criterio estricto** (el del análisis anterior): todo el linaje comparte un residuo y todos los demás taxones
  comparten otro; una columna con un hueco en cualquier taxón no cuenta.
- **ASR**: reconstrucción marginal de proteína con IQ-TREE sobre T1 podado por gen. Hay cambio en la troncal si el
  estado del nodo del linaje difiere del de su nodo padre; es **firme** si ambos tienen PP ≥ 0.90. Se anota si el
  estado derivado está fijado en el linaje y si algún taxón de fuera lo comparte (homoplasia).

| Linaje | Estricto | ASR firme | Firme, fijado y exclusivo | De ellos, radicales (BLOSUM62 < 0) |
|---|---|---|---|---|
| Camelidae | 32 | 238 | **111** | 43 |
| Lamini | 4 | 49 | **19** | 6 |
| Bovidae | 3 | 27 | 11 | |
| Bovini | 4 | 32 | 17 | |

- **Camelidae, por genes:** *FBXO43* 26, *PLCZ1* 12, *WBP2NL* 11, *ITPR2* 10, *ACTL7A*, *MARCKS* y *WEE2* 7 cada uno,
  *ACTL9* 5.
- **Seguimiento de las listas del análisis anterior** (matriz de 23 especies):
  - De sus 75 sustituciones de Camelidae, 73 siguen siendo cambios en la troncal camélida (PP ≥ 0.9). En 48 ningún
    otro taxón tiene el residuo derivado; en 25 aparece en 1-4 grupos externos (convergencia).
  - De sus 88 de Bovidae, 82 dejan de serlo: 52 las comparten también los pécoros no bóvidos (*Cervus*,
    *Odocoileus*, *Giraffa*, *Moschus*), que aquella matriz no tenía.
  - Las 13 de Lamini siguen siendo de su troncal; hay que leerlas con cautela por la introgresión (sección 6).
- **Dominios** (UniProt humano, columna `dominios_uniprot`): en *STIM1*, 8 cambios camélidos, 4 en el dominio luminal
  (uno en la EF-mano 2) y 4 en el C-terminal desordenado; en *WEE2*, 19, la mayoría en el N-terminal desordenado y 3 en
  el dominio quinasa; en *CDC20*, 2, en repeticiones WD.
- **Límites:** ASR de proteína sobre un árbol fijo y con un solo modelo por gen; la troncal camélida se polariza con
  grupos externos lejanos; no hay modelos estructurales.

## 9. Motivo PPxY: *WBP2NL* y su parálogo *WBP2*

Criterio: patrón `PP.Y` sobre la proteína completa. Salidas en `auditoria/wbp2nl_ppxy/` (`a33`) y
`auditoria/wbp2_ppxy/` (`a34`).

**WBP2NL** (copias de PPxY en la proteína de la matriz):

| Grupo | Copias | ¿PPxY en la primera repetición? |
|---|---|---|
| Camelidae (7) | **0** | no: GPPP**AG**YG en *Camelus*, GPPP**TA**YG en Lamini |
| Bovidae, Cervidae, *Giraffa*, *Moschus*, cetáceos, hipopótamo | 2 | sí (GPPPPGY, residuo 183 de *Bos*) |
| *Sus scrofa* | 6 | no |
| *Phacochoerus* | 0 en el modelo; **5** en el genoma | no |
| *Homo* 1, *Mus* 6, *Equus* 1, *Ceratotherium* 1, *Canis* 1, *Myotis* 6 | 1-6 | no |
| *Felis catus* | 0 en el modelo; **2** en el genoma | no |
| *Manis javanica* (y *M. pentadactyla*) | **0** | no |

- **Camelidae es el único linaje de Cetartiodactyla sin ningún PPxY.** Fuera de Cetartiodactyla solo carecen de él
  los pangolines: es una pérdida independiente.
- **El PPxY de la primera repetición es derivado de Cetruminantia**, no ancestral: los camélidos conservan ahí el
  estado del caballo.
- **Gato y facóquero:** sus modelos de RefSeq usan otro sitio de empalme y leen la repetición en otro marco. Sobre su
  locus, miniprot alinea completas, sin cambios de marco, la isoforma normal del tigre (identidad 0.987) y la proteína
  de *Sus* (0.931). Otros félidos tienen en RefSeq las dos isoformas. La región sigue enmascarada en el filtrado; las
  traducciones del genoma solo se usan para el recuento.
- Es una región repetitiva de baja complejidad. Lo sostienen que los 7 camélidos coinciden con su genoma y que el
  patrón es coherente entre familias.

**WBP2.** En el ratón, el knockout de *Wbp2nl* es fértil (Satouh et al. 2015) y WBP2, con PPxY, se localiza igual en
el espermatozoide y activa ovocitos (Hamilton et al. 2018).
- 29 taxones tienen *WBP2* en RefSeq. Todos tienen una isoforma con 3 motivos: PPGY (167), PPPY (197) y PPPPPYY
  (249-250, dos coincidencias solapadas del patrón). Algunas isoformas con otro extremo pierden alguno.
- Vicuña y llama no tienen anotación: blastn del locus de la alpaca contra su ensamblaje y miniprot de la proteína de
  la alpaca dan el gen completo, sin cambios de marco y con los 3 motivos (la llama, en sus dos ensamblajes).
- Guanaco: el exón del primer motivo tiene un indel de 1 nt y 5 diferencias en 30 nt ricos en GC, donde la llama es
  idéntica a la alpaca; es probablemente un error de su ensamblaje, no comprobado con lecturas. Los otros dos motivos
  se conservan. *Bison bonasus* no tiene *WBP2* anotado.
- **Lectura:** la pérdida del PPxY afecta solo a WBP2NL; WBP2 lo conserva en los camélidos. Su consecuencia
  funcional no se deduce de la secuencia, y falta saber si WBP2 está en el espermatozoide camélido.

## 10. *ACTL9* en los perisodáctilos

El modelo de *ACTL9* del caballo de la matriz original era una copia degradada; eso llevó a revisar el gen en los
perisodáctilos (`a25`, `a27`-`a30c`).
- **Caballo: el gen está amplificado y la matriz lleva una copia intacta.**
  - NCBI anota 16 genes «actin-like protein 9» en *Equus*. Hay una copia degradada (clase A: el modelo anterior,
    LOC100064595, con paradas y cambios de marco compartidos por caballo, burro y Przewalski) y copias conservadas
    (clase B). En el caballo hay dos copias B, B1 y B2, con un ORF intacto de 416 aa en el ensamblaje T2T, identidad
    de 0.84-0.86 con el rinoceronte. Ensembl anota las B como codificantes y la A como pseudogén.
  - En RNA-seq de testículo de tres caballos (lecturas únicas por millón; `huecos/rnaseq/recuento_copias.csv`):

    | Muestra | B1 | B2 | A (degradada) |
    |---|---|---|---|
    | Adult testis 4 | 10.7 | 3.8 | 15.0 |
    | Adult testis 13 | 13.5 | 0.9 | 28.8 |
    | Poni Debao | 35.6 | 37.5 | 37.7 |

    Las tres copias se transcriben; el ARN de la A conserva sus cambios de marco (ORF de 137-172 aa).
  - La matriz usa **B1** (LOC100064420, `XP_014597106.3`), que se expresa en los tres caballos y se encadena sin
    diferencias sobre el T2T.
- **Rinoceronte: ninguna copia intacta; fuera de la matriz.**
  - El rinoceronte blanco tiene unas 39 copias en un ensamblaje HiFi independiente. La de la matriz tiene 1 nt de más
    tras el residuo 36, igual en dos ensamblajes de dos tecnologías.
  - La misma lesión (un tramo 4 nt más largo en el mismo sitio) está en la copia ortóloga del rinoceronte negro: es un
    pseudogén compartido por los rinocerontes africanos, no un error de ensamblaje.
  - TOGA da 4 proyecciones «intactas» en rinocerontes, pero todas tienen cambios de marco que TOGA ignora (en el
    10 % inicial del CDS o en pares que se compensan). Ninguna copia del rinoceronte blanco, negro o de Sumatra tiene
    el marco completo; el de Sumatra tiene lesiones distintas. El tapir conserva una copia intacta.
  - No hay literatura sobre *ACTL9* en perisodáctilos. En humanos, *ACTL9* nulo impide la activación del ovocito
    incluso con ICSI (Dai et al. 2021); en cambio, el esperma del rinoceronte blanco activó ovocitos por ICSI sin
    ayuda (Hildebrandt et al. 2018). Sugiere una compensación, con pocos datos.

## Programas y entornos

MAFFT 7.526 y BLAST+ 2.16.0 (micromamba `anotacion`), miniprot 0.18-r281 (`camelidos`), ASTER 1.25 (`aster`), IQ-TREE
3.1.4, PAML 4.10.10, HyPhy 2.5.103, bwa 0.7.19, samtools 1.25, sra-tools 3.4.1 y Python 3.14 de Windows sin
dependencias externas. WSL se llama con `MSYS_NO_PATHCONV=1 wsl -e bash -lc '...'`. Las referencias de los métodos
están en el README.
