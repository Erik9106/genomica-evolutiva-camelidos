# Matriz ampliada: 21 genes × 33 taxones con grupos externos de Laurasiatheria (12 de diciembre de 2026)

**Material del curso de genómica evolutiva, no de la tesis.** Bloque descrito en `../TRASPASO_ampliacion_taxones.md`.
No se modificó ningún dato ni documento del OE1 (`rehacer/`, `tablas/`, `figuras/`, `OE1_ESTADO.md`, `HISTORIAL_OE1.md`,
`INDICE.md`, Avance 1): el OE1 solo se lee. Todo está en esta carpeta.

**Hecho**: descarga, elección de isoforma, contraste de cada secuencia con su locus genómico, revisión de *Sus scrofa*
contra GCF_054392235.1, alineamientos filtrados, árboles por gen, concatenado y factores de concordancia.
**No hecho (a la espera del visto bueno del usuario)**: codeml y HyPhy (estimación de tiempo en la sección 6),
polarización de las sustituciones de linaje (paso 6 del traspaso) y motivo PPxY (paso 8).

## 1. Taxones (33)

| Grupo | Taxones | Fuente |
|---|---|---|
| OE1 (14) | *Homo*, *Mus*, *Sus*, *Bos taurus*, *Capra*, *Ovis*, *Tursiops*, 3 *Camelus*, 2 *Vicugna*, 2 *Lama* | `bioinformatica_OE1/rehacer/final`; *Bos taurus* de `../correccion_bos_taurus/estado_corregido/rehacer/final` en sus 8 genes (26 residuos); *Sus* revisada (sección 3) |
| Bóvidos (5) | *Bos indicus*, *Bos grunniens*, *Bubalus bubalis*, *Bison bison* (haplotipo de bisonte del F1), *Bison bonasus* | `../alineamientos/in` (matriz de 23) |
| Cetartiodactyla (8) | *Phacochoerus africanus*, *Hippopotamus amphibius*, *Delphinapterus leucas*, *Balaenoptera musculus*, *Cervus elaphus*, *Odocoileus virginianus*, *Giraffa tippelskirchi*, *Moschus berezovskii* | RefSeq, ensamblajes de la sección 3b del traspaso |
| Fuera de Cetartiodactyla (6) | *Equus caballus*, *Ceratotherium simum*, *Canis lupus familiaris*, *Felis catus*, *Manis javanica*, *Myotis myotis* | ídem |

- **Beluga en vez de orca**: las dos tienen los 21 genes y coinciden con su genoma. *Delphinapterus* (Monodontidae) rompe
  la rama de Odontoceti fuera de la familia de *Tursiops* (Delphinidae). La orca se descargó y contrastó igualmente.
- **Huecos de la matriz**: *ACTL9* de *Equus* (modelo LOC100064595, con paradas en los codones 33 y 73) y
  *WBP2NL* de *Bos grunniens* (heredado). El resto está completo: 21 genes × 33, menos esos dos.
  - Revisados después contra el genoma (sección 8). *WBP2NL* del yak entra con 313 aa: el modelo leía a través de su
    parada propia.
  - *ACTL9*: LOC100064595 es una copia degradada, pero *Equus* tiene otras copias intactas (sección 10, que corrige
    la conclusión «pseudogén» de la sección 8). **Desde a30c el caballo lleva la copia B1** (LOC100064420) y el
    hueco de *ACTL9* es ahora el **rinoceronte**, cuyas copias son todas pseudogenes (secciones 12-14).
  - Así, los huecos son uno: *ACTL9* de *Ceratotherium simum* (21 genes × 33 menos uno).
- Procedencia de cada secuencia: `seleccion/procedencia_33.csv`.

## 2. Pasos y guiones (`scripts/`, rutas resueltas en `comun.py`)

| Guion | Qué hace | Salida |
|---|---|---|
| `a01_descargar.py` | API REST de NCBI Datasets v2 (no hay CLI): ortólogos desde el GeneID de *Bos* y descarga de proteína, CDS y locus (`FASTA_GENE`). *ORAI1* (sin grupo NCBI Ortholog para *Bos*), *STIMATE* de ciervo y perro y varios LOC se buscaron por símbolo o nombre; quedan anotados en el guion | `datos_ncbi/` |
| `a02_emparejar.py` | proteína ↔ CDS por traducción exacta (1 635 isoformas; 3 sin pareja: modelos con X en codones de parada) | `seleccion/isoformas.json` |
| `a03_base.py` | base fija de 19 taxones (comprueba que de la corrección de *Bos* solo cambia *Bos*) | `base/` |
| `a04_elegir_isoforma.py` + `a04_mafft_wsl.sh` | coste de huecos frente a los 19 fijos (MAFFT `--auto`), desempate NP_ > XP_ y longitud | `seleccion/seleccion_isoformas.csv` |
| `a05_locus.py` + `a05_miniprot_wsl.sh` + `encadenar.py` | contraste de cada secuencia con su locus: miniprot 0.18 (estructura) y encadenado exacto del CDS sobre el locus, nucleótido a nucleótido (diferencias) | `locus/contraste_locus.csv`, `locus/diferencias.csv` |
| `a05b_perro.py` | modelos del perro frente a los 5 ensamblajes de su anotación | `locus/perro_cinco_ensamblajes.csv` |
| `a06_regiones.py`, `a07_leer_reconstruccion.py` | reconstrucción con miniprot sobre regiones sinténicas (con control de parálogo) | `reconstruccion/` |
| `a08_ensamblar.py`, `a08b_sus_residuos.py` | matriz de 33 con las correcciones; residuos de *Sus* frente a los demás taxones | `final/`, `seleccion/correcciones_genoma.csv`, `seleccion/sus_residuos_np.csv` |
| `a09_alinear.py` + `a09_mafft_wsl.sh` | MAFFT 7.526 L-INS-i, hilado verificado, filtro ≥ ceil(n·12/14), barrido de tramos | `alineamientos/` |
| `a10_marcos.py` | ¿los tramos marcados están en otro marco de lectura? Si sí, se enmascaran | `alineamientos/tramos_marco.csv` |
| `a11_arboles_wsl.sh` | IQ-TREE 3.1.4: 21 árboles de CDS (ModelFinder, 1000 UFBoot, **1 hilo por árbol**, semilla 12345), concatenado por particiones, gCF y sCF con **`--scfl 100`** | `arboles/` |
| `a12_clados.py`, `a13_concordancia.py` | clados conocidos en cada árbol de gen; UFBoot, gCF y sCF por nodo | `arboles/clados_*.csv`, `arboles/concordancia_nodos.csv` |
| `a14_colapsar.py` + `a14_contrastes_wsl.sh` | ASTRAL-IV con árboles ML y con ramas UFBoot ≤ 10 colapsadas, wASTRAL híbrido, concatenado particionado sin ITPR1-3 | `arboles/contrastes/` |
| `a15_comparar_topologias.py` | biparticiones de los 5 árboles de especies, RF frente al concatenado y frecuencias de cuarteto | `arboles/contrastes/comparacion_topologias.csv`, `resumen_rf.csv` |
| `a16_candidatas.py` + `a16_pruebas_wsl.sh` + `a16b_resumen.py` | 4 posiciones de *Myotis* (incluida la de Foley et al. 2023): prueba AU con y sin ITPR, puntuación de cuartetos ASTRAL | `arboles/contrastes/pruebas_topologia.csv` |
| `a17_preparar_seleccion.py` + `a17_piloto_wsl.sh` | piloto de selección con límite de 7 h: codeml (M0, modelo de rama con las troncales de Camelidae y Bovidae, CmC frente a M2a_rel, rama con T4) y RELAX (Camelidae frente a Bovidae) | `piloto_seleccion/` |
| `a18_resumir_piloto.py` | LRT, BH, k de RELAX, réplicas que alcanzan el óptimo, tiempos frente al OE1 y extrapolación | `piloto_seleccion/resultados/` |
| `a19_preparar_completo.py` + `a19_completo_wsl.sh` | corrida completa: 3 réplicas más de CmC y M2a_rel, RELAX de los 11 genes pendientes | `piloto_seleccion/` |
| `a20_sitios.py` (con argumentos: otros genes) | sitios que sostienen las señales de *STIM1* y *WEE2*: aporte por sitio a CmC y RELAX, controles de calidad y de linaje; lee los codones de la entrada de codeml y avisa si la matriz cambió después. `python a20_sitios.py CDC20 ATP2A2` escribe `SITIOS_CDC20_ATP2A2.md` | `piloto_seleccion/resultados/sitios/` |
| `a21_preparar_sensibilidad.py` + `a21_sensibilidad_wsl.sh` | pruebas de sensibilidad: *STIM1* sin alpaca (CmC, M2a_rel, RELAX); *WEE2* con RELAX Bovidae frente a los demás rumiantes y aBSREL en Bovidae | `piloto_seleccion/sensibilidad/` |
| `a22_resumir_sensibilidad.py` | resumen de a21 y comparación con la corrida completa | `piloto_seleccion/resultados/sensibilidad/` |
| `a23_preparar_ramasitio.py` + `a23_ramasitio_wsl.sh` | modelo A de rama-sitio de codeml en la troncal de Bovidae de *WEE2* (comprobación de aBSREL) | `piloto_seleccion/sensibilidad/codeml/WEE2_ramasitio/` |
| `a24_camelidos_genoma.py` + `a24_camelidos_wsl.sh` | contraste de las 147 secuencias de camélidos con su genoma: locus RefSeq (miniprot y encadenado) para las 83 XP_, blastn y encadenado sobre el ensamblaje para las 64 reconstrucciones; corrección de la matriz del curso | `locus_camelidos/`, `seleccion/correcciones_camelidos.csv` |
| `a25_huecos_genoma.py` | los dos huecos frente al genoma: *ACTL9* de caballo (copia degradada; la conclusión «pseudogén» la corrige a27) y *WBP2NL* del yak (instalado hasta su parada propia); realineado de *WBP2NL* y enmascarado de marco del gato | `huecos/` |
| `a27_actl9_copias.py` | las copias de *ACTL9* en *Equus*: región del caballo T2T, productos de NCBI, ORF, identidad con grupos externos y clasificación de TOGA | `huecos/copias/`, `huecos/toga/` (fuera de git) |
| `a28_actl9_rnaseq_wsl.sh` + `a28_actl9_rnaseq.py` | expresión de las tres copias de *ACTL9* en RNA-seq de testículo de 3 caballos: lecturas únicas por copia, cobertura y ORF con los alelos de cada caballo | `huecos/rnaseq/` (BAM fuera de git) |
| `a29_auditoria_copias.py` + `a29_auditoria_wsl.sh`, `a29_cds_copias.py`, `a29_rinoceronte.py` + `a29_rinoceronte_wsl.sh` | revisión de copias en los 21 genes × 33 taxones: todos los genes del mismo nombre en NCBI, identidad de cada copia, CDS y exones de la de la matriz; *ACTL9* del rinoceronte en dos ensamblajes | `auditoria/` |
| `a30_actl9_rinoceronte_negro.py` + `a30_actl9_rinoceronte_negro_wsl.sh` | *ACTL9* del rinoceronte negro (VGP, HiFi) frente al blanco: modelos RefSeq y cambios de marco de cada copia frente a B1 del caballo | `auditoria/actl9_perisodactilos/rinoceronte_negro/` |
| `a30c_actl9_instalar.py` | *ACTL9*: instala B1 del caballo (CDS encadenado sin diferencias sobre el T2T) y saca al rinoceronte; después, a09 (solo se realinea *ACTL9*), a10 y `marco_gato` de a25 | `final/ACTL9.*`, `huecos/actl9_B1/`, `seleccion/procedencia_33.csv` |
| `a30b_actl9_toga_rinocerontes.py` + `a30b_actl9_toga_rinocerontes_wsl.sh` | *ACTL9* en TOGA para 6 ensamblajes de rinoceronte (4 especies) y 4 de tapir: clase y mutaciones de cada proyección, y marco de lectura de cada copia sobre su secuencia | `auditoria/actl9_perisodactilos/toga/` (tablas crudas de TOGA en `huecos/toga/`, fuera de git) |
| `a31_genoma_restantes.py` | contraste con su genoma de los 10 taxones que faltaban (*Homo*, *Mus*, *Capra*, *Ovis*, *Tursiops* y los 5 bóvidos de la ampliación previa): encadenado exacto de 210 CDS sobre el locus RefSeq o el ensamblaje del bisonte; corrección de la matriz del curso | `locus_restantes/`, `seleccion/correcciones_restantes.csv` |
| `a32_repeticiones.py` + `a32_repeticiones_wsl.sh` | repetición tras a24, a25, a30c y a31: archivo de lo anterior (`anterior_a32/`), árboles de gen de *ACTL9*, *CCNB1*, *PLK1*, *PLCZ1*, *WBP2NL* y *CDK1*, concatenado y gCF/sCF (a11-a13), comprobación de la topología de T1, codeml y RELAX de esos 6 genes, a26 y tabla de antes y después | `arboles/`, `piloto_seleccion/`, `sustituciones/`, `piloto_seleccion/resultados/a32_antes_despues.csv` |
| `a33_wbp2nl_ppxy.py` + `a33_wbp2nl_ppxy_wsl.sh` | paso 8: motivo PPxY de *WBP2NL* en los 33 taxones; *WBP2NL* de félidos, suidos y pangolines en RefSeq; miniprot de proteínas en el marco normal sobre el locus del gato y del facóquero | `auditoria/wbp2nl_ppxy/` |
| `a34_wbp2_ppxy.py` + `a34_wbp2_ppxy_wsl.sh` | PPxY del parálogo *WBP2* en los 33 taxones (RefSeq); en *V. vicugna*, *L. guanicoe* y *L. glama*, blastn del locus de la alpaca contra su ensamblaje y miniprot de la isoforma X1 | `auditoria/wbp2_ppxy/` |
| `a26_sustituciones_linaje.py` + `a26_asr_wsl.sh` | paso 6: sustituciones de linaje con 33 taxones, con el criterio estricto del 09 y con reconstrucción ancestral de IQ-TREE sobre T1; seguimiento de las 75 + 13 del 09; dominios de UniProt | `sustituciones/` |

Matriz final: **17 380 codones** tras el filtro (`alineamientos/resumen_alineamientos.csv`).

## 3. Contraste con el genoma (lección de *Bos taurus*)

Se contrastaron **332 secuencias** (312 modelos elegidos de los 15 taxones nuevos y las 20 de *Sus* del OE1 que tienen
locus RefSeq) con el locus de su propio gen. **300 coinciden base a base. Las 32 restantes:**

1. **Los 5 NP_ elegidos en los taxones nuevos**: 4 no coinciden con su genoma. El de *ATP2A2* del gato
   (`NP_001009216.1`) lleva **K435E y F437V**: el genoma tiene E y V, como el consenso de SERCA2. Los otros 3
   (*ATP2A2* de caballo y perro, *ATP2B1* de perro) solo difieren en una base sinónima. Se instalaron las bases del
   genoma. El quinto (*PLCZ1* de caballo) coincide.
2. ***Sus scrofa* frente al ensamblaje nuevo (GCF_054392235.1, RS_2026_06).** Las 20 accesiones del OE1 siguen en
   la anotación con la misma secuencia. Pero 7 de sus 12 NP_ llevan bases que el ensamblaje nuevo no tiene:
   - *ATP2B1* D33E y V34L, *PLCZ1* Q34R, P81S, D137Y, N184D y L254P, y *STIM1* P400S, más sinónimas en *ATP2A2*,
     *CDC20*, *ORAI1* y *WEE2*.
   - **7 de los 8 residuos de NP_ no aparecen en ningún otro de los 32 taxones**, y el residuo del genoma es el de
     *Phacochoerus* y el de todos los demás (`seleccion/sus_residuos_np.csv`). Es el mismo patrón de error de cDNA
     que en *Bos*. Solo *PLCZ1* Q34R es ambiguo (Q en 11 taxones).
   - Se instalaron las bases del genoma nuevo. El CDS corregido se encadena sobre el locus sin ninguna diferencia.
   - ***ACTL7A* de *Sus***: la proteína del OE1 (`KAO0126703.1`) es idéntica en el ensamblaje nuevo (miniprot,
     identidad 1.0); el CDS difiere en un codón sinónimo (11) y en el codón de parada. Se usa el del ensamblaje nuevo. Sigue sin modelo RefSeq;
     en RS_2026_06 el modelo de *ACTL7B* (`XP_084848520.1`, 569 aa) tiene un exón 5' que solapa el locus de *ACTL7A*
     en la hebra contraria.
   - **No se tocó el OE1.** Si se quiere adoptar, *ATP2B1*, *PLCZ1* y *STIM1* son los genes que cambian de proteína.
3. **Perro**: la Release 106 anota cinco ensamblajes y sus modelos son un mosaico de razas. 16 de 21 difieren de
   UU_Cfam_GSD_1.0 (el verificado), casi siempre en bases sinónimas, pero **18 de 21 coinciden exactamente con algún
   ensamblaje de perro** y se conservan. Los 3 restantes:
   - *ATP2A2* y *ATP2B1* (NP_): bases de UU instaladas.
   - *MARCKS*: un indel en marco dentro de la repetición de alaninas en los cinco ensamblajes; se usa la versión de
     UU, con +30 nt.
4. **XP_ que RefSeq modificó para compensar un indel del ensamblaje**: 7 modelos con cambio de marco frente a su
   locus. Son *ACTL9* de rinoceronte, *CCNB1* y *CDC20* de facóquero, *FBXO43* de gato y pangolín, *ITPR1* del
   rorcual y *ORAI1* del hipopótamo (este último con 3 sitios). No se inventan bases: **se enmascaran el codón del
   sitio y sus dos vecinos** (NNN), en total 27 codones.
5. **Artefactos del método, resueltos y documentados en `encadenar.py`**:
   - el primer exón codificante de *CALM1* es solo «ATG»;
   - el primer intrón de *PLCZ1* es un **intrón U12 de tipo AT-AC** (exón 1 = `ATGGAGAACAA`);
   - límites de exón ambiguos (…AG|G…).

**Retrocopias**: el número de exones codificantes es idéntico en todos los taxones para *CALM1* (5), *CCNB1* (9) y
*ORAI1* (2). Ningún modelo elegido es una copia procesada. Los *ORAI1* anotados como LOC (6 taxones) se agrupan donde
deben en el árbol del gen.

**Reconstrucciones desde el genoma** (`reconstruccion/reconstrucciones.csv`):
- ***FBXO43* de caballo**: el gen no está anotado en el ensamblaje T2T (GCF_041296265.1), pero **está intacto**:
  4 exones, 672 aa, sin paradas ni cambios de marco, identidad 0.90 con el rinoceronte. Cae dentro del intervalo
  anotado de *RGS22*, que es su vecino en perro y humano. Es un fallo de anotación, no una pérdida.
- ***ACTL7A* del rinoceronte**: ORF sin intrones de 448 aa, a 3.7 kb de *ACTL7B*. Identidad 0.92 con el *ACTL7A* de
  *Bos* frente a 0.60 con *ACTL7B*.

## 4. Alineamientos

- **Barrido de tramos**: marca 15 pares gen × taxón. Siete son de *Mus*, como en los bloques anteriores (la rama larga
  del grupo externo). `a10_marcos.py` traduce cada tramo en los tres marcos:
  - **Dos están leídos en otro marco que el resto de mamíferos**: el extremo C de *WBP2NL* (la región de repeticiones
    PPxY) del **gato** (columnas 170-236) y del **facóquero** (165-288). Los dos modelos coinciden con su genoma.
    Se enmascaran en los alineamientos filtrados; las versiones sin enmascarar están en `*.filt.sin_enmascarar.fasta`.
  - **Interesa para el paso 8 (motivo PPxY)**. Queda por ver si es un cambio de marco real o un error de ensamblaje en
    una repetición; el facóquero es un ensamblaje de lecturas cortas.
  - El resto de los tramos está en el marco correcto: es divergencia real y se conserva, como las marcas de *Mus*.
    Son el extremo N de *ACTL7A* de *Manis*, *FBXO43* de *Myotis*, la repetición de *MARCKS* del perro, el conector
    de *PLCZ1* del perro, el C-terminal de *WBP2NL* del perro y *WEE2* de *Manis* y *Myotis*.
- ***ATP2A2***: perro, gato, pangolín, murciélago y *Odocoileus* solo tienen SERCA2a (997 aa) en RefSeq. El filtro de
  ocupación retira la cola de SERCA2b; quedan 997 columnas. **Pero las últimas columnas no son homólogas** (sección
  18): alinean el final propio de SERCA2a (…AILE) con el de SERCA2b, y de ahí sale la señal de CmC de *ATP2A2*.

## 5. Árboles

- **21 árboles de gen** (`arboles/genes/`, `arboles/gene_trees.cds.nwk`). Los clados conocidos se recuperan en casi
  todos los genes (`arboles/clados_resumen.csv`):

  | Clado | Genes | Clado | Genes |
  |---|---|---|---|
  | Camelidae | 21/21 | Cetacea | 20/21 |
  | Suina | 21/21 | Cetartiodactyla | 18/21 |
  | Ruminantia | 21/21 | Laurasiatheria | 18/21 |
  | Cervidae | 21/21 | Artiofabula | 14/21 |
  | Lamini | 20/21 | Ferae | 11/21 |

  Fallan los nodos profundos y cortos en genes cortos (*CALM1*, *CDK1*). En algunos genes *Homo* + *Mus* no salen
  juntos (aviso de IQ-TREE «Branch separating outgroup is not found»).
- **Concatenado** (lnL −249 342.5 tras a32; −249 299.5 en la primera corrida; `arboles/concat/`): Camelidae, hermano
  del resto de Artiodactyla; Suina; Whippomorpha + Ruminantia; *Moschus* + Bovidae; Perissodactyla + Ferae (UFBoot 54;
  antes 56); *Myotis* como hermano de Cetartiodactyla (UFBoot 74, antes 76; en una versión anterior de este texto ponía, por error, «en la base de
  Fereuungulata»). Ver los contrastes en la sección 5b. Concordancia (`arboles/concordancia_nodos.csv`; valores tras
  a32, sección 16, con la misma topología; los de la primera corrida, en `arboles/anterior_a32/`):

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

**Lectura**:
- El nodo alpaca + *Lama* sigue en el ≈ 50 % del OE1.
- Los nodos que polarizan la rama troncal camélida son cortos y discordantes en sitios (sCF 37-44, cerca del
  33 % de tres topologías igual de apoyadas). Es la separación rápida de Cetartiodactyla.
- Para codeml y RELAX conviene usar el árbol de especies fijo (el concatenado) y no los árboles de gen.

## 5b. Contrastes del árbol de especies (`arboles/contrastes/`)

Motivo: elegir el árbol fijo de codeml y RELAX. En los concatenados pueden pesar mucho unos pocos genes (Shen et al.
2017, doi:10.1038/s41559-017-0126), y los ITPR1-3 aportan el 46 % de los codones. ASTRAL resume árboles de gen y es
consistente bajo separación incompleta de linajes. Herramientas: ASTER 1.25 (astral4 v1.25.4.8, wastral v1.25.3.8;
entorno micromamba `aster`, no hay Java en WSL) e IQ-TREE 3.1.4.

| Árbol | Qué es | RF frente al concatenado |
|---|---|---|
| ASTRAL A | 21 árboles ML por gen | 2 |
| ASTRAL B | ramas con UFBoot ≤ 10 o sin soporte colapsadas (13 ramas en 5 genes: CALM1 6, CDK1 3, STIMATE 2, CDC20 1, MARCKS 1; Zhang et al. 2018) | 2 |
| wASTRAL C | cuartetos ponderados por UFBoot y longitud de rama | 2 |
| Concatenado sin ITPR | 18 particiones, MFP, 1000 UFBoot (lnL −138 173.6) | 4 |

**Todo Cetartiodactyla es idéntico en los cinco árboles.** Las diferencias están solo en la posición de *Myotis*
respecto de Cetartiodactyla (CET), Perissodactyla + Ferae (ZOO) y Ferae:

| Topología | Prueba AU con 21 genes (ΔlnL) | Prueba AU sin ITPR (ΔlnL) | Cuartetos ASTRAL (normalizado) |
|---|---|---|---|
| T1 concatenado: ((CET, *Myotis*), ZOO) | **1** (0) | 0.086 (15.8) | 0.94403 |
| T2 ASTRAL A, B y C: (CET, (ZOO, *Myotis*)) | 0.236 (10.4) | 0.244 (6.5) | **0.94424** |
| T3 concatenado sin ITPR: (CET, (PER, (FER, *Myotis*))) | 0.317 (9.2) | **1** (0) | 0.94416 |
| T4 Foley et al. 2023: (*Myotis*, (CET, ZOO)) | 0.075 (13.9) | **0.025** (18.0) | 0.94331 |

Prueba AU con 10 000 réplicas RELL y modelos por partición ya ajustados (`best_model.nex`). Con `best_scheme.nex`,
la optimización con `-n 0` se cortaba en 100 pasos sin converger: lnL −249 351 frente a −249 299; la ordenación
era la misma.

- **Interpretación:**
  - T4 es la topología del análisis de 241 genomas de Zoonomia (Scrotifera, Fereuungulata y Zooamata, con poca
    discordancia; Foley et al. 2023, doi:10.1126/science.abl8189). Estos 21 genes codificantes no la recuperan y,
    sin los ITPR, la rechazan.
  - Es la «zona anómala» de Laurasiatheria. Los exones dan señales contradictorias ahí (Doronina et al. 2017,
    doi:10.1101/gr.210948.116; 2022, doi:10.3390/genes13050766), y el nodo CET + *Myotis* tiene frecuencias de
    cuarteto de 0.36 / 0.24 / 0.40 (`comparacion_topologias.csv`).
  - Estos genes no dan información fiable sobre la posición de *Myotis*, y no hace falta: las ramas de interés
    (troncales de Camelidae y Bovidae) son iguales en las cuatro topologías.
- **Lamini:**
  - Alpaca + *Lama* sale en los cinco árboles, con probabilidad posterior local de ASTRAL de 0.61 a 0.76 y cuartetos
    de 0.50 / 0.10 / 0.40.
  - La alpaca desciende de la vicuña (Kadwell et al. 2001, doi:10.1098/rspb.2001.1774), pero los genomas de alpaca
    llevan introgresión de llama (Pallotti et al. 2023, doi:10.1186/s12864-023-09547-3). Este clado refleja
    probablemente esa introgresión y no la historia de las especies.
  - Las sustituciones polarizadas en las ramas de alpaca, *Lama* y vicuña (paso 6) son las más expuestas a la
    hemiplasia (Hibbins et al. 2020, doi:10.7554/eLife.63753).
- **Para codeml y RELAX:**
  - Árbol principal: T1 (`arboles/concat/concat.treefile`), que es el de máxima verosimilitud de estos datos.
  - Sensibilidad: el modelo de rama con T4 (`topologias_candidatas.nwk`, línea 4). Si la omega de la troncal camélida
    no cambia, la elección entre topologías es indiferente.

## 6. Piloto de selección (7 h, 12-13 de diciembre de 2026)

Guiones `a17_preparar_seleccion.py` (entradas, árboles marcados, `codeml.ctl`), `a17_piloto_wsl.sh` (dos colas con
hora límite) y `a18_resumir_piloto.py` (pruebas, BH y tiempos). Todo en `piloto_seleccion/`; las tablas completas,
en `piloto_seleccion/resultados/RESUMEN.md`. Árbol fijo: T1 (`arboles/concat/concat.treefile`).

**Ejecución.** Del 12 de diciembre a las 23:33:44 al 13 a las 06:33:44 (-05). 14 procesos de codeml y 2 trabajos de
RELAX de 5 hilos (24 núcleos, 15 GB).
- codeml: **168 de 168** análisis terminados (21 genes × M0, rama T1 ×2, CmC ×2, M2a_rel ×2, rama T4). La cola acabó
  a las 02:05.
- RELAX: **10 de 21** genes. *PLK1* y *WEE2* se cortaron a la hora límite; 8 no llegaron a empezar (los 5 más
  largos, entre ellos los tres ITPR).
- RELAX de *MARCKS* falló al primer segundo de cálculo: HyPhy detuvo el ajuste GTR inicial porque la verosimilitud
  guardada y la recalculada diferían en 4 × 10⁻⁴ (error numérico interno, `relax/MARCKS.relax.log`). Se repite
  con `ENV=TOLERATE_NUMERICAL_ERRORS=1`, como sugiere el propio mensaje.

**Tiempo.** Con 33 taxones cada análisis tardó una mediana de **12 a 15 veces** lo que tardaba con los 14 taxones
del OE1 (intervalo 6-29), no 3 a 6 veces como se había estimado en el traspaso. RELAX tardó 9-10 s por codón y
trabajo de 5 hilos sin codeml en paralelo (17-23 s con la máquina llena).

**codeml** (mejor réplica; LRT con 2 g. l.; q de BH sobre 21 genes):
- *Modelo de rama* (troncal Camelidae y troncal Bovidae frente al fondo): ningún gen pasa q < 0.05. Los p más bajos
  son los de *WEE2* (p = 0.0096, q = 0.20) e *ITPR1* (p = 0.025, q = 0.26). Las troncales tienen pocas sustituciones: ω = 0.0001 (ninguna no
  sinónima) y ω = 999 (ninguna sinónima, en *MARCKS* y *WEE2*) son estimaciones en el borde, no valores reales.
- *Modelo C de clados frente a M2a_rel*: 4 genes con q = 0.016. Esta prueba mide si la clase de sitios divergente
  tiene distinto ω en Camelidae, en Bovidae y en el fondo; no es una prueba de selección positiva.

  | Gen | LRT | ω2 fondo / Camelidae / Bovidae | Sitios en la clase | Réplicas |
  |---|---|---|---|---|
  | *STIM1* | 11.8 | 0.36 / **1.16** / 0.04 | 10 % | coinciden |
  | *CDC20* | 12.6 | 0.16 / 0.17 / 0.0001 | 28 % | CmC: r1 en un óptimo 19 unidades peor |
  | *WEE2* | 14.3 | 0.29 / 0.07 / 0.46 | 44 % | difieren (8.6 unidades en CmC) |
  | *ATP2A2* | 11.6 | 3.3 / 1.1 / 19.3 | **0.2 %** | difieren (10.7 en CmC y 5.6 en M2a_rel); r0 de cada modelo queda en otro óptimo |

  *STIM1* es el único resultado estable: las dos réplicas llegan al mismo óptimo y la clase divergente de
  Camelidae tiene ω ≈ 1. El de *ATP2A2* descansa en unos pocos codones con ω alto y no debe leerse hasta revisar
  esos sitios en el alineamiento.
- **Convergencia: el punto débil del piloto.** En 22 pares de réplicas la lnL difiere en más de 0.01, casi todos de
  CmC y M2a_rel. En los ITPR la diferencia llega a 86 y 184 unidades. Con dos puntos de partida no basta: en la
  corrida completa CmC y M2a_rel necesitan al menos 5 réplicas, alguna con ω2 inicial pequeño, y la comprobación
  de que CmC y M2a_rel llegan al mismo tipo de solución.
- *Sensibilidad a la topología*: el ω de la troncal de Camelidae con T4 (Foley et al. 2023) cambia menos de 0.006
  en todos los genes; los mayores cambios son los de *STIMATE* (0.061 → 0.066) y *ATP2B1* (0.041 → 0.038).

**RELAX** (Camelidae como prueba, Bovidae como referencia): en los 10 genes terminados ninguno tiene q < 0.3. Los
valores de p más bajos son los de *CDC20* (k = 0.26, p = 0.041) y *WBP2NL* (k = 0.25, p = 0.062); en los dos, k < 1
apuntaría a relajación en Camelidae. Con 11 genes pendientes, los q cambiarán.

**Lo que faltaba y la estimación que se hizo al terminar el piloto** (misma máquina):
- RELAX de los 11 genes pendientes (13 754 codones): unas 36 h-trabajo a 9.5 s por codón. Con 4 trabajos de 5 hilos,
  **10-14 h**; los tres ITPR (unas 7 h cada uno) marcan el mínimo.
- 3 réplicas más de CmC y M2a_rel para los 21 genes: unas 37 CPU-h (las dos del piloto sumaron 25). Con 14 procesos,
  **unas 3-4 h**, compartiendo la máquina con RELAX.
- En total, **12-16 h** de máquina si se lanzan juntos. Tardó 5 h 52 min (sección 6b).

## 6b. Corrida completa (13 de diciembre de 2026)

Guiones `a19_preparar_completo.py` (3 réplicas más de CmC y M2a_rel con ω inicial 0.05, 0.8 y 3.0; cola de RELAX con
los 11 genes pendientes, del más largo al más corto) y `a19_completo_wsl.sh` (lanza `a17_piloto_wsl.sh` con esas colas;
*MARCKS* con `ENV=TOLERATE_NUMERICAL_ERRORS=1`). Mismas entradas que el piloto (a19 comprueba su sha256) y mismo
registro, marcado con "fase: completa" en `registro/entorno.txt`.

**Ejecución.** De 06:56 a 12:48 (5 h 52 min): 8 procesos de codeml y 4 trabajos de RELAX de 4 hilos.
- codeml: **126 de 126** réplicas nuevas (38 CPU-h; la cola acabó a las 11:46). En total, 294 análisis.
- RELAX: **11 de 11** genes (21 h-trabajo); *MARCKS* terminó con la opción de tolerancia. En total, 21 de 21.
- Tardó menos de lo estimado (12-16 h): los genes largos de RELAX corrieron mucho más rápido por codón que los del
  piloto (*ITPR3*: 1.8 h, 2.4 s por codón, frente a unas 7 h estimadas a 9.5 s por codón). La extrapolación lineal
  desde genes cortos sobrestimaba los largos.

**Convergencia de codeml.** De los 42 modelos CmC y M2a_rel (5 réplicas cada uno), en 35 al menos 2 réplicas llegan a
la mejor lnL (a 0.01 o menos). En 7 CmC solo una: *ACTL7A*, *ACTL9*, *CCNB1*, *ITPR3*, *MARCKS*, *PLCZ1* y *PLK1*; en
*ACTL7A*, *CCNB1* y *PLK1* las demás quedan a menos de 0.5. Ninguno de los 7 es significativo, y un CmC mal optimizado
hace la prueba conservadora (LRT subestimado). El modelo de rama de *WBP2NL* (2 réplicas, difieren en 1.6) tampoco
está confirmado. La mejor réplica de las 4 pruebas significativas ya era la del piloto: las réplicas nuevas confirmaron
esos óptimos, no los cambiaron. Tras la repetición de a32 (sección 16) son 38 de 42: quedan con una sola réplica en el
óptimo los CmC de *ACTL7A*, *ACTL9*, *ITPR3* y *MARCKS*, y las 2 réplicas del modelo de rama de *WBP2NL* coinciden.

**codeml, resultados finales** (las tablas completas, en `piloto_seleccion/resultados/RESUMEN.md`):
- *Modelo de rama*: igual que en el piloto, ningún gen con q < 0.05.
- *Modelo C de clados frente a M2a_rel*: los mismos 4 genes con q = 0.016, ahora con el óptimo repetido en 3-5
  réplicas de CmC y 2-5 de M2a_rel (*STIM1* 4/5 y 5/5; *CDC20* 3/5 y 4/5; *WEE2* 3/5 y 3/5; *ATP2A2* 3/5 y 2/5). El de
  *ATP2A2* sigue descansando en el 0.2 % de los sitios. **Es un artefacto** (sección 18): todo su LRT sale del
  último codón, que alinea residuos no homólogos de dos isoformas.

**RELAX, resultados finales** (q de BH sobre los 21 genes):

| Gen | k | LRT | p | q | Lectura |
|---|---|---|---|---|---|
| *WEE2* | **3.12** | 18.7 | 1.5 × 10⁻⁵ | **0.0003** | intensificación en Camelidae respecto de Bovidae |
| *STIM1* | **0.45** | 13.3 | 0.00026 | **0.003** | relajación en Camelidae respecto de Bovidae |
| *ITPR1* | 1.38 | 5.6 | 0.017 | 0.12 | no significativo |
| *CDC20* | 0.26 | 4.2 | 0.041 | 0.22 | no significativo |

Los otros 17 genes, q ≥ 0.25.

**Las dos pruebas coinciden en *STIM1* y *WEE2*:**
- ***STIM1*.** En CmC, la clase divergente tiene ω = 1.16 en Camelidae, 0.36 en el fondo y 0.04 en Bovidae; RELAX da
  k = 0.45. Encaja mejor con una **relajación de la restricción en camélidos** que con selección positiva: ω ≈ 1 es lo
  esperable si la restricción se pierde, y k < 1 acerca los ω a 1.
- ***WEE2*.** En CmC, la clase divergente tiene ω = 0.07 en Camelidae frente a 0.46 en Bovidae y 0.29 en el fondo;
  RELAX da k = 3.12. Indica **restricción más fuerte en camélidos que en bóvidos**. RELAX compara un grupo con otro:
  el mismo resultado se leería como relajación en Bovidae (la troncal de Bovidae tiene ω = 999 en el modelo de rama,
  es decir, ninguna sustitución sinónima, lo que no aclara la dirección).
- *CDC20* (CmC q = 0.016: ω de la clase divergente 0.0001 en Bovidae frente a 0.16-0.17 en el resto) apunta en la
  misma dirección que su RELAX (k = 0.26), pero RELAX no es significativo tras BH.

**Cautelas.**
- Son las mismas secuencias analizadas con dos modelos: la coincidencia refuerza la lectura, pero no son pruebas
  independientes.
- Un error de alineamiento o de anotación en pocos codones puede producir estas señales: hay que revisar en
  `alineamientos/` los sitios que más aportan en *STIM1* y *WEE2* antes de interpretarlas (la base de *STIM1* de *Sus
  scrofa* ya se corrigió desde su genoma; sección 3).
- La introgresión de llama en la alpaca (sección 5b) afecta a las ramas internas de Lamini, que entran en el grupo
  de prueba de RELAX y en el clado Camelidae de CmC.
- Es un curso con 21 genes elegidos de antemano: los q corrigen solo dentro de este conjunto.

**Siguientes pasos posibles** (no lanzados): ~~revisar los sitios de *STIM1* y *WEE2*~~ (hecho, sección 6c); RELAX con `--models All` en esos
dos genes para ver la distribución de ω de cada grupo; polarizar las sustituciones de linaje (paso 6); motivo PPxY de
*WBP2NL* en los taxones nuevos, con el cambio de marco del gato y del facóquero (paso 8); *WBP2NL* del yak.

## 6c. Revisión de los sitios de *STIM1* y *WEE2* (13 de diciembre de 2026)

Guion `a20_sitios.py`; tablas en `piloto_seleccion/resultados/sitios/` (`SITIOS.md` y un CSV por gen con todos los
codones). Para cada codón:
- **CmC.** Aporte del sitio al LRT, calculado con la lnL de cada sitio (`lnf`) de la mejor réplica de CmC y de
  M2a_rel. La suma de todos los sitios da el LRT.
- **RELAX.** Evidence ratio del sitio (2 ln ER).
- **Residuos** de Camelidae, Bovidae y el resto.
- **Marcas** de los controles de alineamiento (a10) y de correcciones desde el genoma.

Además, controles de calidad y de linaje:
- cambios exclusivos de cada especie: un exceso es la huella de error de secuencia de los NP_ de *Bos* y *Sus*;
- diferencias de aminoácido y sinónimas por par dentro de cada grupo;
- en qué linaje cae cada cambio, polarizado con el grupo externo.

**Ninguna especie de camélido ni de bóvido muestra la huella de error de secuencia.** Los camélidos tienen 0 cambios
de aminoácido exclusivos en *STIM1* y como mucho 2 en *WEE2*; el máximo de los bóvidos es *Bubalus* en *WEE2*, con 9
(y 5 sinónimos), en su rama larga. En *STIM1*, ningún sitio principal cae en un tramo marcado por el control de a10. En
*WEE2*, varios caen en tramos marcados del ratón (que cubren casi todo el gen), de *Myotis* o del pangolín. Son tramos
de divergencia en el mismo marco, que se conservaron, y no afectan a camélidos ni bóvidos.

**STIM1: la señal es frágil y depende de la discordancia alpaca-llama.**
- **Concentración.** El LRT de CmC (11.8) se concentra en pocos sitios: los 5 primeros suman 11.4. En RELAX solo 15
  sitios tienen 2 ln ER > 0.1, y 12 de los 15 principales coinciden con los de CmC.
- **Los dos sitios que más pesan en las dos pruebas** son el 441 (N→S) y el 604 (S→T): aportan 3.5 y 3.1 al LRT, y
  su 2 ln ER es de 7.7 cada uno, el doble que cualquier otro. Los residuos derivados los tienen **solo la alpaca y la
  llama**, no la vicuña ni el guanaco.
  - En el árbol fijo (T1) la alpaca es hermana de guanaco + llama, así que ese patrón exige dos cambios paralelos.
  - Es el patrón de la introgresión de llama en la alpaca (sección 5b). Los cambios que no siguen el árbol inflan ω
    en las ramas donde se colocan (hemiplasia; Mendes y Hahn 2016).
  - **Sin esos dos sitios, el LRT de CmC baja a 5.2 (p ≈ 0.07)**. Es una resta directa, sin reoptimizar.
- **El resto de la señal** son cambios coherentes con el árbol:
  - **en la troncal de Camelidae** (los 7 camélidos comparten el residuo derivado): 23 L→F, 43 A→E, 52 P→L, 101 V→A,
    525 M→T, 529 Q→L, 558 I→M, 600 P→L y 608 H→T, varios en la región C-terminal (codones 525-608). En 23, 525 y 558
    el residuo derivado aparece también en 2 o 3 taxones fuera de Camelidae;
  - **entre Camelini y Lamini**: 7, 28, 533 y 542.
- **Los bóvidos casi no cambian *STIM1*.** Su cociente de aminoácido / sinónimas por par es 0.06, frente a 0.40 en
  camélidos. Por eso RELAX y CmC ven a los camélidos "relajados" en comparación.
- **Lectura:** hay una aceleración moderada de los cambios de aminoácido en la troncal de los camélidos, pero la
  significación de CmC descansa en dos sitios que contradicen el árbol. No se sostiene como resultado robusto.

**WEE2: la señal es difusa y la producen los bóvidos, no los camélidos.**
- **Difusa.** 116 sitios aportan más de 0.1 al LRT de CmC. Sin los dos principales queda en 11.5 (p ≈ 0.003). En
  RELAX, 511 sitios tienen 2 ln ER > 0.1.
- **Lo que la produce es la evolución de aminoácidos en Bovidae**:
  - por par, los bóvidos tienen 26.2 diferencias de aminoácido y 15.7 sinónimas (cociente 1.67); los camélidos, 4.1 y
    16.0 (0.26);
  - Bovidae tiene 45 sitios con residuo exclusivo y Camelidae, 13.
- **Los cambios de Bovidae siguen la filogenia** y se reparten en varios linajes: 14 en la troncal de *Bos* +
  *Bison*, 13 en Caprinae (*Capra* + *Ovis*), 7 en la troncal de Bovini y 9 en *Bubalus*. Se concentran en los
  extremos N y C de la proteína (codones 1-100 y 451-550). Varias especies independientes comparten cada cambio: no
  es un error de una secuencia.
- **Lectura:** RELAX da k = 3.1 porque compara Camelidae con un grupo de referencia acelerado. Los camélidos
  evolucionan con normalidad; lo excepcional es Bovidae, con relajación o selección positiva en varios de sus linajes.
  La pregunta adecuada es otra: Bovidae como grupo de prueba frente a los demás rumiantes.

**Límites.**
- Las secuencias de camélidos vienen del OE1 y en este bloque no se contrastaron con su genoma (sección 3). Hecho
  después (sección 7): las de *STIM1* y *WEE2* coinciden con su genoma en los 7 camélidos.
- Los aportes por sitio no se reoptimizan: sirven para ordenar sitios y estimar la dependencia, no como prueba nueva.

**Pruebas de sensibilidad propuestas** (lanzadas después; resultados en la sección 6d):
1. *STIM1* sin *Vicugna pacos*: CmC y M2a_rel con 5 réplicas (unos 15-20 min con 10 procesos) y RELAX (unas 2 h).
2. *WEE2*: RELAX con Bovidae como prueba y los demás rumiantes como referencia (1-1.5 h), y aBSREL sobre las ramas
   de Bovidae para ver en cuáles hay selección episódica (1-2 h).

Juntas, unas 2-3 h de máquina.

## 6d. Pruebas de sensibilidad de *STIM1* y *WEE2* (13 de diciembre de 2026)

Guiones `a21_preparar_sensibilidad.py` (entradas, árboles marcados y ctl), `a21_sensibilidad_wsl.sh` (10 procesos de
codeml y 3 trabajos de HyPhy de 4 hilos) y `a22_resumir_sensibilidad.py`. Mismos ajustes que la corrida completa:
5 réplicas de CmC y M2a_rel con distinto ω inicial; HyPhy con `--multiple-hits Double+Triple --srv Yes`; RELAX en
modo clásico con `--models Minimal` y 20 puntos de inicio. Entradas y su sha256 en `piloto_seleccion/sensibilidad/entradas/`;
registro de tiempos y entorno en `piloto_seleccion/sensibilidad/registro/`; resumen en
`piloto_seleccion/resultados/sensibilidad/SENSIBILIDAD.md`.

**Tiempos** (13:13-14:35, 81 min): codeml de 11 a 17 min por réplica; aBSREL 9 min; RELAX de *STIM1* 66 min y de
*WEE2* 82 min. Las estimaciones previas (2-3 h) se quedaron largas.

**1. *STIM1* sin *Vicugna pacos* (32 taxones).** Quitar la alpaca elimina la discordancia alpaca-llama de la sección 6c.

| | Con alpaca | Sin alpaca |
|---|---|---|
| CmC frente a M2a_rel: LRT (p) | 11.79 (0.0028) | 8.47 (0.015) |
| ω de la clase divergente: fondo / Camelidae / Bovidae | 0.36 / 1.16 / 0.038 | 0.29 / 0.65 / 0.0009 |
| RELAX Camelidae frente a Bovidae: k (p) | 0.45 (0.0003) | 0.50 (0.0009) |

- Las dos pruebas siguen siendo significativas sin la alpaca (p nominales, una sola prueba por análisis). La resta
  de los dos sitios de la sección 6c (LRT ≈ 5.2) era más severa: quitar la alpaca deja los residuos de la llama como
  un cambio en una sola rama, que el modelo ya no tiene que explicar con dos cambios paralelos.
- **Lo que cambia es la lectura.** El ω de Camelidae en la clase divergente baja de 1.16 a 0.65: sin la alpaca no
  queda ninguna estimación por encima de 1. El modelo C sigue detectando que esa clase de sitios evoluciona distinto
  en camélidos y bóvidos, pero es porque los bóvidos están casi inmóviles (ω = 0.0009), no porque los camélidos
  muestren selección positiva.
- **Lectura:** *STIM1* tiene una restricción algo más relajada en Camelidae que en Bovidae (RELAX k ≈ 0.5, robusto a
  la alpaca), con cambios en la troncal de los camélidos. No hay apoyo para selección positiva en camélidos.

**2. *WEE2*: Bovidae como grupo de prueba.**
- **RELAX, Bovidae (15 ramas) frente a los demás rumiantes** (*Cervus*, *Odocoileus*, troncal de Cervidae, *Giraffa*,
  *Moschus*): **k = 0.46, p = 0.014**. Relajación en Bovidae: ω ≈ 0.57-0.59 en Bovidae frente a 0.29-0.32 en los
  demás rumiantes. Confirma que el k = 3.1 de la corrida completa (Camelidae frente a Bovidae) lo produce un
  Bovidae acelerado.
- **aBSREL en las ramas de Bovidae** (13 probadas: aBSREL borró por longitud cero dos ramas internas de *Bos*):
  - **solo la troncal de Bovidae** pasa la corrección de Holm (p = 7 × 10⁻⁹, LRT = 40.4, ω sin límite);
  - según la reconstrucción ancestral de aBSREL, esa rama tiene **7 cambios no sinónimos y ningún sinónimo**
    (codones 65, 255, 302, 363, 436, 543 y 562); ninguno cae en tramos marcados de rumiantes;
  - las ramas con más cambios no son significativas, con ω entre 0.47 y 1.2: troncal de *Bos* + *Bison* (17 no
    sinónimos y 6 sinónimos), Caprinae (16 y 11), *Bubalus* (14 y 11).
- **Cautela con la troncal de Bovidae.** Es una rama corta y sin ningún cambio sinónimo, así que su ω no tiene límite
  superior. Un LRT de 40 es mucho más de lo que dan 7 cambios no sinónimos contra 0 sinónimos. Cuenta aproximada:
  con ω = 1, entre el 25 y el 30 % de los cambios de una sola base serían sinónimos, y la probabilidad de no ver
  ninguno en 7 es de 0.08 a 0.13, lo que equivale a un LRT de 4 a 5. Por eso el p de aBSREL probablemente está
  inflado. Lo que sí apoyan los datos es un episodio corto de cambios de aminoácido en la troncal de Bovidae.
- **Lectura provisional** (antes de la comprobación del punto 3): relajación repartida por Bovidae, más un posible
  episodio de cambio en su troncal. No hay señal de selección en camélidos.

**3. Comprobación con el modelo A de rama-sitio de codeml** (`a23_preparar_ramasitio.py`, `a23_ramasitio_wsl.sh`;
14:43-14:59, 15 min con 6 procesos). La troncal de Bovidae es la rama de primer plano. Se compara ω2 libre con ω2 = 1
fijo, con 3 réplicas de cada uno (κ inicial 2, 1 y 4). Este modelo no tiene variación de la tasa sinónima entre sitios
ni cambios múltiples.
- **LRT = 1.48, p = 0.22 con χ² de 1 g. l.** (0.11 con la mezcla 50:50). No es significativo. La nula llega al mismo
  óptimo en las 3 réplicas y la alternativa en 2 de 3.
- El ω2 de la troncal sube al tope de codeml (999), porque esa rama no tiene cambios sinónimos. Aun así, ω = 1 explica
  los datos casi igual de bien: con 7 cambios en total, que no haya ninguno sinónimo puede ser azar.
- Los sitios con probabilidad posterior BEB de ω > 1 son los codones 255, 302 y 562, con probabilidades entre 0.55 y
  0.75; ninguno llega a 0.95.
- **Lectura:** el LRT de 40 de aBSREL no se reproduce. El LRT de codeml (1.5) está en el orden de la cuenta
  aproximada (4 a 5 como máximo). El episodio de la troncal de Bovidae no es un resultado robusto.

**Conclusión de *WEE2*:** la señal es una relajación de la restricción repartida por los linajes de Bovidae (RELAX
k = 0.46 frente a los demás rumiantes). Ni los camélidos ni una rama concreta de Bovidae muestran selección
positiva que resista las comprobaciones.

## 7. Contraste de las secuencias de camélidos con su genoma (13 de diciembre de 2026)

Las 147 secuencias de camélidos (7 especies × 21 genes) venían de `rehacer/final` del OE1 sin el contraste de la
sección 3. Guiones `a24_camelidos_genoma.py` (pasos `descargar`, `preparar`, `regiones`, `leer` y `corregir`) y
`a24_camelidos_wsl.sh`; salidas en `locus_camelidos/` (`contraste_camelidos.csv`, `diferencias_camelidos.csv`) y
`seleccion/correcciones_camelidos.csv`. Unos 2 min de máquina.

**Procedencia** (`tablas/OE1_procedencia_294.csv` del OE1, solo lectura). El cuadre es 83 + 64 = 147:
- **83 de RefSeq (XP_)**: *C. ferus* 21, *C. bactrianus* 20, *C. dromedarius* 21 y *V. pacos* 21. Seis llevan un exón
  restituido por el OE1 y una (*PLCZ1* de *V. pacos*) un reinicio N-terminal.
  - *STIMATE* de *C. dromedarius* es `XP_010983437.2` (LOC105093287). Se añadió en el paso 8 del OE1 y no figura en
    `seleccion_final_isoformas.csv`: por eso esa tabla tiene 20 XP_ del dromedario.
- **64 reconstrucciones propias**: las 63 de *V. vicugna*, *L. guanicoe* y *L. glama* (sus ensamblajes no tienen
  anotación) y *WBP2NL* de *C. bactrianus*. En esta última, el único modelo RefSeq lleva un exón 7 espurio con un
  codón de parada (paso 9 del OE1).

**Método.**
- **XP_**: el locus del gen se pide a NCBI Datasets por la accesión de la proteína. Los 83 están anotados en un solo
  ensamblaje por especie: GCF_009834535.1 (*C. ferus*), GCF_048773025.1 (*C. bactrianus*), GCF_036321535.1
  (*C. dromedarius*) y GCF_048564905.1 (*V. pacos*). Después, miniprot y encadenado exacto del CDS del OE1, como en
  a05.
- ***WBP2NL* de *C. bactrianus***: el locus de NCBI acaba en el exón espurio, así que se usa el del OE1 (gen ± 5 kb,
  NC_133550.1).
- **Lamini**: blastn del CDS contra el ensamblaje (bases BLAST del OE1). Se toma el bloque colineal con identidad
  ≥ 95 % que más CDS cubre, se extrae con ±10 kb del `.fna.gz` y se encadena el CDS sobre él.
  - El filtro del 95 % es necesario: en *CDK1* de vicuña, los primeros aciertos son una retrocopia sin intrones al
    91 % (scaffold35); el gen está en el scaffold250.
  - En *L. glama* se prueban los dos ensamblajes, porque el OE1 usó uno u otro según el gen. 16 reconstrucciones
    coinciden con Fan 2020; las otras 5 (*ACTL9*, *FBXO43*, *MARCKS*, *ORAI1* y *STIM1*), con el ensamblaje
    cromosómico (HiC).

**Resultado: 141 de 147 coinciden base a base.**
- **Las 64 reconstrucciones coinciden con su ensamblaje**, y también las 21 de *C. bactrianus* y las 21 de *V. pacos*.
  Que coincidan es en parte circular: las reconstrucciones salen de esos mismos ensamblajes. Lo que se comprueba es
  que el CDS se encadena sin diferencias, con empalmes y en el bloque ortólogo, no en una retrocopia.
- *CALM1* (7 taxones) y *FBXO43* de *C. ferus* encadenan sin diferencias, pero con una cobertura de 0.995-0.999. El
  primer exón codificante de *CALM1* es solo «ATG», y el encadenado lo resuelve como microexón sin contarlo en la
  cobertura (sección 3, punto 5).
- **Las 6 que difieren (7 sitios) son todas de *Camelus*.** miniprot marca los mismos cambios de marco.

| Gen | Taxón | Diferencia frente al genoma | Causa | Corrección en el curso |
|---|---|---|---|---|
| *CCNB1* | *C. ferus* | el genoma tiene 1 nt más (codón 31) | XP_ con «frameshifts :: corrected 1 indel» en RefSeq | codones 30-32 enmascarados |
| *PLK1* | *C. ferus* | 1 nt más (codón 596) | ídem, 1 indel | codones 595-597 enmascarados |
| *ATP2A2* | *C. ferus* | 1 nt más en los codones 631 y 743 | ídem, «corrected 2 indels» | codones 630-632 y 742-744 enmascarados |
| *WBP2NL* | *C. ferus* | 1 nt más (G, codón 280) dentro del tramo restituido por el OE1 | el tramo del OE1 se salta una base del genoma; el genoma del dromedario no la tiene | codones 279-281 enmascarados |
| *PLCZ1* | *C. ferus* y *C. dromedarius* | el genoma tiene un codón GTA (Val360) que el CDS no tiene | la restitución del OE1 tomó el GT de GTA por un donante de empalme | GTA instalado desde el genoma |

- **Los tres XP_ de *C. ferus*** son la misma clase que los 7 modelos de la sección 3, punto 4. El ensamblaje de
  *C. ferus* (2019) tiene indels de una base que RefSeq compensa en el modelo. **En *CCNB1* la compensación deja un
  residuo falso:** *C. ferus* tiene A31 y los otros 6 camélidos tienen T31 (ACT). En *PLK1* y *ATP2A2*, el residuo de
  *C. ferus* es el mismo que el de los demás camélidos.
- ***PLCZ1***: los otros 5 camélidos tienen V en esa columna (*C. bactrianus* por su propio XP_), y *C. ferus* y
  *C. dromedarius* tenían un hueco. Con el codón del genoma, el CDS corregido se encadena sin diferencias.
- **Aplicación.** El enmascarado y el codón instalado ocupan columnas que ya existían. Por eso se parchearon `final/`,
  `alineamientos/in/`, `prot.aln` y los filtrados (también los `sin_enmascarar` de *WBP2NL*) sin realinear. Al
  repetir el hilado y el filtro de a09 sobre lo parcheado salen los mismos filtrados, y el filtro conserva las mismas
  columnas (17 380 codones). En la matriz del curso hay ahora 42 codones enmascarados (27 + 15) y 2 instalados.
- **Efecto en lo ya corrido.** Los árboles y la selección (secciones 5-6d) se hicieron con la matriz anterior y no se
  repiten.
  - *STIM1* y *WEE2* no cambian: sus 7 camélidos coinciden con el genoma.
  - En *ATP2A2* (CmC, q = 0.016) y *PLK1*, el enmascarado no quita ninguna diferencia de aminoácido. *PLK1* se
    repitió en a32; *ATP2A2* no (se omitió de la lista; sección 18: esos 6 codones aportan 0.05 al LRT).
  - En *CCNB1* (sin señal) se quita una sustitución falsa en la rama terminal de *C. ferus*.
  - En *PLCZ1* (sin señal), las dos V nuevas son las de los demás camélidos.
- **OE1 (no se toca; queda para que el usuario decida).** El OE1 tiene los mismos defectos: la Val360 ausente en
  *PLCZ1* de *C. ferus* y *C. dromedarius*, la base saltada en *WBP2NL* de *C. ferus* y los tres modelos compensados de
  *C. ferus* (el A31 de *CCNB1* es un residuo falso).

## 8. Los dos huecos de la matriz, buscados en el genoma (13 de diciembre de 2026)

Guion `a25_huecos_genoma.py` (pasos `equidos`, `analizar`, `instalar` y `marco_gato`); salidas en `huecos/`
(`huecos.csv`, `actl9_lesiones_equidos.csv`, `ncbi/`, `miniprot/`).

**1. *WBP2NL* del yak: se incorpora.**
- El único modelo, `XP_086260487.1` (322 aa, Bosgru_T2T1.0), lleva una X en el residuo 314.
- Su CDS se encadena sin ninguna diferencia sobre el locus, y el codón 314 es un TAG del genoma. RefSeq lee a través
  de una parada real.
- Los 313 residuos anteriores terminan en «…QQETSLPTTSSS», como *Bos*, *Bison* y *Bubalus*. *B. mutus*
  (`XP_005907247.2`, otro ensamblaje, sin X) acaba en el mismo punto.
- Se instalan los codones 1-313. *WBP2NL* pasa a 33 taxones; las columnas filtradas siguen siendo 288 y el total,
  17 380 codones.
- Se realineó *WBP2NL* con la receta de a09 (MAFFT L-INS-i) y se repitieron el hilado, el filtro y a10.
  - Los otros 20 genes se regeneran idénticos.
  - MAFFT recoloca al gato y al facóquero dentro de la repetición C-terminal, y el barrido deja de marcar las
    ventanas 170-191 del gato, que quedan justo por debajo del umbral de 0.80.
  - La prueba de marco sobre 170-202 sigue dando otro marco (marco leído 0.25, marco +1 0.47 frente a *Homo*), así
    que se restituye el enmascarado anterior (170-236) con el paso `marco_gato`. **Si se repite a10, hay que repetir
    `marco_gato`.**

**2. *ACTL9* de caballo: la copia del modelo es un pseudogén; el hueco se mantiene.** *Corregido en la sección 10:
la conclusión de que* ACTL9 *se perdió en* Equus *es falsa; lo que sigue vale solo para la copia LOC100064595.*
- El único modelo, `XP_005614791.2` (LOC100064595, gen sin intrones, ensamblaje TB-T2T), tiene paradas en los codones
  33 y 73. Además, RefSeq insertó 7 N en 5 sitios del CDS para compensar cambios de marco.
- miniprot de *ACTL9* de rinoceronte, perro, gato, *Bos* y humano sobre el locus da 5-7 cambios de marco, paradas e
  identidad de 0.67-0.71. Para comparar, los pares funcionales de la matriz están entre 0.81 y 0.88: el rinoceronte
  frente al perro, un par mucho más lejano, da 0.81.
- **Las lesiones son compartidas por los équidos.** En la región sinténica junto a *ADAMTS10* de *E. przewalskii*
  (GCF_037783145.1) y *E. asinus* (GCF_041296235.1):
  - miniprot da el mismo cuadro (6-11 cambios de marco, identidad de ~0.70);
  - el contexto de 13 nt de cada lesión del caballo está en el burro (9 de 9) y en Przewalski (8 de 9; el noveno
    difiere por una base vecina).
  - Esta copia se degradó antes de que *Equus* se diversificara.
- El BLAST remoto contra `refseq_genomes` no salió de la cola de NCBI en 20 min; se usó la sintenia.
- **No se incorpora**: es un pseudogén, y en los modelos de selección añadiría una rama sin restricción.
- **Error de esta sección:** miniprot se corrió con `-N 1` (solo el mejor alineamiento) y las ventanas de Przewalski y
  del burro no incluían las demás copias. Ver la sección 10.

**Efecto en lo ya corrido.** Los árboles y la selección de *WBP2NL* se hicieron sin el yak y con el alineamiento
anterior, y no se repiten: *WBP2NL* no tenía ninguna señal.

## 9. Paso 6: sustituciones de linaje con los grupos externos (13 de diciembre de 2026)

Guiones `a26_sustituciones_linaje.py` (pasos `preparar`, `uniprot` y `leer`) y `a26_asr_wsl.sh`. Salidas en
`sustituciones/`:
- `sustituciones_33.csv`: todos los cambios de linaje, con los dos criterios, sus probabilidades, la homoplasia y los
  dominios;
- `seguimiento_23_a_33.csv`: las sustituciones del 09;
- `asr/`: IQ-TREE;
- `uniprot/`.
Se adaptó `../scripts/09_sustituciones_linaje.py`, que no se modificó. Unos 2 min de máquina.

**Criterios.**
1. **Estricto (el del 09)**: todo el linaje comparte X y todos los demás taxones comparten Y ≠ X; una columna con un
   hueco o una X en cualquier taxón no cuenta.
2. **Reconstrucción ancestral (ASR)**: reconstrucción marginal de proteína con IQ-TREE 3.1.4 sobre T1 podado por gen
   (ModelFinder con LG, WAG y JTT; un hilo).
   - Hay cambio en la troncal si el estado más probable del nodo del linaje difiere del de su nodo padre. Es «firme» si
     ambos tienen PP ≥ 0.90.
   - Se anota si el estado derivado está fijado en el linaje y qué taxones de fuera lo comparten (homoplasia).
   - Este criterio no pierde un cambio porque un grupo externo tenga otro residuo, ni porque un taxón tenga un hueco.

**Resultado** (columnas filtradas: 17 380 por linaje). Cifras tras a32 (sección 16), que solo cambió *ACTL9*: el
caballo B1 sustituye al rinoceronte; entre paréntesis, las de la primera corrida.

| Linaje | Estricto | ASR firme | Firme, fijado y exclusivo (ningún otro taxón tiene el residuo) | De ellos, radicales (BLOSUM62 < 0) |
|---|---|---|---|---|
| Camelidae | 32 | 238 (239) | **111** (112) | 43 |
| Lamini | 4 | 49 | **19** (21) | 6 (7) |
| Bovidae | 3 | 27 | 11 | |
| Bovini | 4 | 32 | 17 | |

**Seguimiento de las sustituciones del 09 (23 taxones).**

| Linaje del 09 | Siguen estrictas | Solo ASR, exclusivas | Solo ASR, con homoplasia | Ya no son de linaje |
|---|---|---|---|---|
| Camelidae (75) | 32 | 17 (1 con PP < 0.9 tras a32) | 25 | 1 (*PLCZ1* 367 K>R: R en 4 grupos externos) |
| Lamini (13) | 4 | 5 (1 con PP < 0.9) | 4 | 0 |
| Bovidae (88) | 3 | 1 | 2 | **82** |
| Bovini (14) | 4 | 3 | 4 | 3 |

- **Las 75 de Camelidae resisten la polarización.** 73 siguen siendo cambios en la troncal de los camélidos con
  PP ≥ 0.9 (74 antes de a32: en *ACTL9* 384 T>S la PP del nodo padre baja a 0.88). De ellas, 48 (antes 49) tienen
  un estado derivado que ningún otro de los 33 taxones tiene. En las 25 restantes, el residuo derivado aparece en
  1-4 grupos externos, sobre todo *Myotis*, *Manis*, *Felis*, *Canis* y los perisodáctilos: son
  convergencias, no cambios exclusivos del linaje.
- **El criterio estricto pierde muchos cambios reales.** Con 33 taxones solo quedan 32, porque basta un grupo externo
  con otro residuo o un hueco. La reconstrucción ancestral da 111 cambios fijados y exclusivos en la troncal de
  Camelidae (112 antes de a32). Por genes: *FBXO43* 26, *PLCZ1* 12, *WBP2NL* 11, *ITPR2* 10, *ACTL7A*, *MARCKS* y
  *WEE2* 7 cada uno, *ACTL9* 5.
- **Bovidae: con 23 taxones eran sobre todo cambios de Pecora.** De las 88, 82 dejan de ser de Bovidae. En 52, el
  residuo «derivado» lo tienen también los cuatro pécoros no bóvidos (*Cervus*, *Odocoileus*, *Giraffa* y *Moschus*),
  que la matriz de 23 no tenía. Es el efecto de muestrear los grupos externos cercanos.
- **Lamini**: 13 de 13 siguen siendo cambios en su troncal. Hay que leerlos con cautela por la introgresión de la llama
  en la alpaca (sección 5b).
- **Dominios** (UniProt humano; columna `dominios_uniprot`). Sobre los cambios fijados y firmes en la troncal de
  Camelidae de los genes con señal de selección:
  - *STIM1*: 8 cambios. Cuatro en el dominio luminal (A45E, P54L, V103A en la EF-mano 2, L23F) y cuatro en el
    C-terminal citoplásmico desordenado (M527T, Q531L, I560M, H610T). Concuerda con la relajación moderada de 6d.
  - *WEE2*: 19 cambios, la mayoría en el N-terminal desordenado; 3 en el dominio quinasa (N332S, K389T, V451M).
  - *CDC20*: 2, en las repeticiones WD 2 y 6.
  - *ATP2A2*: 5, todos en dominios citoplásmicos o luminales; ninguno en un segmento transmembrana ni en un sitio de
    unión anotado.
  Las posiciones son las del residuo humano de la columna, que la tabla da junto al residuo de UniProt.
- **Límites.**
  - La ASR es de proteína, sobre un árbol fijo (T1) y con un solo modelo por gen.
  - En la troncal de Camelidae, la PP alta se apoya en grupos externos lejanos, porque Tylopoda no tiene otra familia
    viva.
  - Los modelos estructurales (5.2.5 de la tesis) no existen; los dominios salen de UniProt.

## 10. Las copias de *ACTL9* en *Equus* (13 de diciembre de 2026; corrige la sección 8)

Guion `a27_actl9_copias.py` (pasos `descargar` y `analizar`; miniprot y MAFFT en WSL). Salidas en `huecos/copias/`.
Las tablas crudas de TOGA quedan en `huecos/toga/`, fuera de git.

**Resultado: *Equus* no perdió *ACTL9*.** Tiene el gen amplificado en tándem en el cromosoma 7, y LOC100064595, la
copia que se usó como modelo, es la única degradada.
- **NCBI anota 16 genes «actin-like protein 9» en *Equus*:** 3 en caballo (TB-T2T), 3 en Przewalski, 7 en burro y
  2 en cebra (`copias_actl9.csv`).
- **Hay dos clases de copia:**
  - **Clase A, degradada.** LOC100064595 en caballo, LOC106844479 en burro y el gen que NCBI llama *ACTL9* en la
    cebra. Son todos modelos «corrected» de RefSeq, con una identidad de 0.68-0.71 con los grupos externos.
  - **Clase B, conservada.** En el caballo son LOC100064420 (`XP_014597106.3`) y LOC111774307 (`XP_023501301.2`),
    sin corrección de RefSeq. A esta clase pertenecen también 1 copia de Przewalski, 6 del burro y 1 de la cebra.
    Su identidad es de 0.84-0.86 con el rinoceronte y de 0.80-0.81 con el humano, en el rango de los pares
    funcionales de la matriz (rinoceronte-perro 0.81).
- **Sobre el genoma del caballo T2T** (NC_091690.1, región 54.90-55.40 Mb), las dos copias B tienen un ORF de 416 aa
  sin interrupciones, que empiezan en 54,995,657 y 55,137,237 (`orf_caballo_T2T.csv`). miniprot `-N 20` las alinea
  sin cambios de marco.
- **Ensembl (EquCab3)** anota las dos copias B como `protein_coding` y la A (7:54,772,786) como `pseudogene`.
- **TOGA** (Kirilenko et al. 2023, referencia hg38; `toga_actl9.csv`):
  - Przewalski: una copia B intacta y ortóloga 1:1.
  - Burro HLequAsi1: una copia B intacta y ortóloga 1:1.
  - Caballo EquCab3: las dos copias B salen como «pérdida incierta», con una deleción de 2 pb en cada una. Ninguna
    de las dos deleciones está en el T2T.
  - Cebras y el otro burro: solo proyecta la copia A, que da por perdida.
  - TOGA tampoco es fiable aquí para el rinoceronte (faltante o perdido en 5 de 6 ensamblajes): es un gen de un solo
    exón y con muchas copias.
- **Literatura** (PubMed, Consensus y Scholar Gateway): no hay ningún trabajo sobre *ACTL9* en équidos, ni sobre
  pérdida ni sobre duplicación. Lo publicado es la función en el espermatozoide humano y de ratón:
  - *ACTL9* forma con ACTL7A, ACTRT1 y ACTRT2 un complejo de la teca perinuclear;
  - sus variantes bialélicas causan fallo de fecundación (Dai et al. 2021, AJHG, doi:10.1016/j.ajhg.2021.02.004; Zhang
    et al. 2022, Development, doi:10.1242/dev.200489).
- **Qué falta verificar:**
  - Que las copias B se expresan en testículo (RNA-seq), y cuál.
  - Que las deleciones de 2 pb de EquCab3 no son reales en la población. Esto requiere llamado de variantes sobre
    lecturas de varios caballos, con cuidado de mapeo: las copias B se parecen un 97-99 % entre sí. Ensembl no tiene
    variantes registradas en ellas, lo que indica que las lecturas cortas no se asignan bien a cada copia.
  - Con qué copia ocupar el hueco de la matriz. Todas las copias B son co-ortólogas del *ACTL9* de los demás
    mamíferos, así que es una decisión de diseño.
  - La expresión se comprobó después (sección 11).

## 11. Expresión de las copias de *ACTL9* en testículo (13 de diciembre de 2026)

Guiones `a28_actl9_rnaseq_wsl.sh` (descarga con sra-tools 3.4.1, entorno `sra`; bwa mem 0.7.19; samtools 1.25) y
`a28_actl9_rnaseq.py`. Salidas en `huecos/rnaseq/`; los BAM, que solo guardan las lecturas mapeadas, quedan fuera de
git.
- **Muestras:** testículo adulto de tres caballos:
  - SRR29640975 y SRR29640978 (PRJNA1129498, «Adult testis 4» y «Adult testis 13»);
  - SRR25740279 (PRJNA1005486, poni Debao).
  Son 88-114 millones de lecturas cada una. Se mapearon contra la región de 500 kb del caballo T2T que contiene
  las tres copias.
- **Lectura única:** solape de al menos 80 nt con el gen, NM ≤ 4 y AS − XS ≥ 4, es decir, al menos un desajuste
  mejor que en cualquier otro sitio. Las copias B difieren en 23 de 1251 nt; la A se distingue con facilidad.
- **Recuento** (lecturas únicas por millón; `recuento_copias.csv`):

  | Muestra | B1 LOC100064420 | B2 LOC111774307 | A LOC100064595 (degradada) |
  |---|---|---|---|
  | Adult testis 4 | 10.7 | 3.8 | 15.0 |
  | Adult testis 13 | 13.5 | 0.9 (16 % del gen cubierto) | 28.8 |
  | Poni Debao | 35.6 | 37.5 | 37.7 |

  - Las tres copias se transcriben en testículo.
  - B1 se expresa en los tres caballos, con lecturas únicas sobre el 98-100 % del gen.
  - B2 se expresa en dos caballos. En «Adult testis 13» casi no tiene lecturas únicas: puede ser una variante de
    número de copias o una expresión muy baja; no se comprobó.
- **La copia A se transcribe, pero el transcrito está roto** (`orf_por_muestra.csv`):
  - En ningún caballo hay indels frente al T2T en ninguna copia (ningún sitio con indels en ≥ 20 % de las lecturas).
  - Con los alelos mayoritarios de cada caballo aplicados, el ORF más largo de A es de 137-172 aa en los tres. Los
    cambios de marco del genoma están en el ARN.
  - Las copias B dan 416 aa en los tres caballos.
- **Conclusión:**
  - El caballo usa las copias B, intactas y expresadas; B1 en todos los individuos.
  - La copia A es un pseudogén transcrito, algo frecuente en genes duplicados de testículo. Sus lesiones quedan
    confirmadas en tres caballos más, que es lo que habría aportado un llamado de variantes.
- **Límites:**
  - El ARN no demuestra que haya proteína.
  - Tres individuos de dos proyectos.
  - El recuento es de lecturas, sin normalizar por longitud ni por profundidad efectiva; no es una medida de
    expresión diferencial.

## 12. Revisión de copias en los 21 genes × 33 taxones (13 de diciembre de 2026)

Motivo: el error de *ACTL9* en el caballo (secciones 8 y 10), donde la matriz tenía la copia degradada de un gen con
varias copias. Guiones a29; salidas en `auditoria/`.
- **Búsqueda** (`a29_auditoria_copias.py`):
  - Para cada gen, todos los genes de NCBI con su nombre oficial o el de UniProt (copias, LOC y pseudogenes) en las
    30 especies anotadas.
  - Sus proteínas se añadieron al alineamiento con MAFFT `--add --keeplength`.
  - Por copia se calcularon la identidad con la secuencia de la matriz y la identidad media y máxima con los demás
    taxones (`auditoria_copias.csv`).
  - La mayoría de los genes tienen una sola copia por especie. Hay varias en *ACTL9*, *CALM1*, *CCNB1*, *CDC20*,
    *CDK1*, *ACTL7A* y *WEE2*.
- **Casos con varias copias** (`a29_cds_copias.py`, `cds_copias.txt`), comparados a nivel de CDS y número de exones,
  porque varias copias pueden dar la misma proteína y codeml trabaja con codones:
  - En todos menos *ACTL9*, la matriz lleva el gen original con varios exones. Las demás copias son retrocopias de
    un exón o parálogos con menos identidad.
  - *CALM1*: los 9 taxones comprobados son idénticos a su gen *CALM1*, no a *CALM2* ni *CALM3* (las tres dan la
    misma proteína). La distancia de 0.96 entre *Bos taurus*/*B. indicus* y yak/bisontes está en los genomas.
  - *CCNB1* de oveja: el modelo de la matriz (`XP_027835835.1`, 9 exones) y el actual de RefSeq (`XP_060256319.1`,
    8 exones) encadenan los dos sin diferencias sobre el locus. La estructura de 9 exones es la de los demás
    rumiantes, así que se mantiene.
- **Taxones sin anotación** (vicuña, guanaco, llama y bisonte europeo): identidad de nucleótidos ≥ 0.995 con su
  pariente en los 21 genes. No hay indicios de copia equivocada.
- ***ACTL9* del rinoceronte: no hay ninguna copia intacta** (`a29_rinoceronte.py` + `_wsl.sh`,
  `actl9_perisodactilos/copias_rinoceronte.csv`).
  - RefSeq anota 4 copias, todas modelos «corrected» (LOW QUALITY PROTEIN). El ensamblaje RefSeq (GCF_057802395.1)
    es solo de Oxford Nanopore.
  - En un ensamblaje independiente PacBio HiFi + Illumina (GCA_023653735.1, otro individuo; en `genomas/`) hay
    unas 39 copias de *ACTL9*, casi todas en andamios no asignados.
  - Las dos mejores están en el cromosoma 39. La de la matriz tiene 1 nt de más hacia el codón 37 (los codones
    37-39 que a05 enmascaró) y también pierde su parada final. LOC147912160 tiene 2 nt de más hacia el codón 102.
    (Aquí se decía «pierde»; a30 corrigió el sentido de la lesión, sección 13.)
  - Las mismas lesiones aparecen en los dos ensamblajes; las demás copias tienen 3-5 cambios de marco.
  - Identidad con *ACTL9* B1 del caballo: 0.86. El rinoceronte, como el caballo, amplificó *ACTL9*, pero no
    conserva ninguna copia con un marco de lectura completo.
- **Laguna detectada:** las secuencias del OE1 de *Homo*, *Mus*, *Capra*, *Ovis* y *Tursiops*, y las de los
  5 bóvidos de la ampliación previa, no se contrastaron con su genoma actual. Solo se hizo con *Sus*, *Bos taurus*,
  los camélidos y los 14 taxones nuevos. Cerrada con a31 (sección 15).

## 13. *ACTL9* del rinoceronte: literatura y rinoceronte negro (13 de diciembre de 2026)

Petición del usuario: consultar la literatura antes de decidir si se saca el rinoceronte de *ACTL9*. Guion a30; salidas
en `auditoria/actl9_perisodactilos/rinoceronte_negro/`.
- **Literatura** (PubMed, Scholar Gateway, Consensus y OpenAlex; los mismos temas que la sección 10 para équidos):
  - Nada publicado sobre *ACTL9* en rinocerontes ni en perisodáctilos, ni sobre su amplificación o pérdida.
  - Lo publicado sobre *ACTL9* es de humano y ratón: las variantes homocigotas causan fallo total de fecundación
    incluso con ICSI, porque PLCζ no se sitúa en la teca perinuclear (Dai et al. 2021,
    [10.1016/j.ajhg.2021.02.004](https://doi.org/10.1016/j.ajhg.2021.02.004)). ACTL9 forma un complejo de Arp
    testiculares con ACTRT2, ACTRT3, ACTL7A y ACTL7B que estabiliza PLCζ a través de CAPZA3 (Ruan et al. 2026,
    [10.1073/pnas.2608548123](https://doi.org/10.1073/pnas.2608548123)).
  - Genomas del rinoceronte blanco: Wang et al. 2025 (norte, [10.1073/pnas.2401207122](https://doi.org/10.1073/pnas.2401207122)),
    Zhou et al. 2026 (sur, Nanopore + Hi-C, 100.68 Mb de duplicaciones segmentarias,
    [10.3390/biology15120924](https://doi.org/10.3390/biology15120924)) y Ruggeri et al. 2026 (reanotación,
    [10.1371/journal.pone.0340594](https://doi.org/10.1371/journal.pone.0340594)). Ninguno trata *ACTL9*.
  - Carga genética (Wilder et al. 2024, [10.1111/eva.13683](https://doi.org/10.1111/eva.13683)): hicieron RNA-seq de
    testículo de un macho del norte para anotar, pero el artículo no da la accesión. En SRA no hay RNA-seq de
    testículo de ningún rinoceronte: solo células madre, PGCLC, células de la granulosa y sangre.
  - **Dato funcional indirecto** (Hildebrandt et al. 2018, [10.1038/s41467-018-04959-2](https://doi.org/10.1038/s41467-018-04959-2)):
    con ICSI, el esperma congelado de un macho del sur activó ovocitos de rinoceronte **sin activación artificial**
    (19 inyectados, 6 divididos, 3 blastocistos). Solo el esperma del norte, de mala calidad, necesitó pulsos
    eléctricos. Con *ACTL9* nulo, en humanos la ICSI fracasa del todo, así que en el rinoceronte la falta de una
    copia intacta no impide la activación del ovocito: hay compensación o alguna copia aporta función. Son pocos
    ovocitos y es un dato indirecto.
- **Rinoceronte negro** (*Diceros bicornis minor*, GCF_020826845.1, VGP: PacBio HiFi + Bionano + Hi-C):
  - RefSeq anota 29 genes *ACTL9*: 27 pseudogenes y 2 codificantes, los dos LOW QUALITY PROTEIN con indels
    corregidos (`modelos_refseq.csv`). Las 4 copias del blanco también lo son.
  - Cambios de marco frente a B1 del caballo (`cambios_de_marco.csv`; «+n nt» son bases que sobran en el genoma):

    | Copia | Blanco (Nanopore y HiFi) | Negro (HiFi) |
    |---|---|---|
    | Matriz (`ACTL9`) y su probable ortóloga (`ACTL9`, GeneID 131403613) | +1 nt tras el residuo 36 | +1 nt tras el residuo 36, más otros dos |
    | LOC147912160 y LOC131394634 | +2 nt tras el residuo 101 | +1 nt tras el residuo 368 |

  - **La lesión de la copia de la matriz es compartida.** El blanco y el negro tienen en el mismo sitio un tramo de
    16 nt (`GAC CCC CGC CCC CAG` frente a `GAC ACC AGC CCC CAG`), 4 nt más largo que el de la copia sin lesión
    (`GAC CCC CCT AGC`). Que tres ensamblajes, dos tecnologías y dos especies den la misma longitud hace muy
    improbable un error de homopolímero. La lesión es anterior a la separación de *Ceratotherium* y *Diceros*.
  - El otro par tiene lesiones distintas en cada especie, así que se degradó por separado. La copia del negro solo
    altera los últimos 48 residuos (una G de más en `GGG`), pero esa especie no está en la matriz.
- **TOGA y búsqueda ampliada de copias** (a30b, a petición del usuario; `toga/lesion.csv`, `toga/tramo_res25_45.txt`):
  - TOGA (referencia hg38) tiene 6 ensamblajes de rinoceronte (blanco del norte ×2, blanco del sur, negro ×2,
    Sumatra e indio) y 4 de tapir. Solo da *ACTL9* como «intacto» en el negro del VGP (HLdicBicMin2, 2 de 32
    proyecciones) y en el de Sumatra (HLdicSum1, 2 de 14), siempre como ortólogo 1:muchos.
  - **Esas 4 proyecciones «intactas» tienen cambios de marco.** TOGA los enmascara: ignora el 10 % inicial y el final
    del CDS y los pares de cambios de marco que se compensan.
    - Negro 3701 (pseudogén LOC131403143 en RefSeq): +1 nt en el codón 19 y la lesión compartida (+4 en el codón 37
      de TOGA), los dos en el 10 % inicial.
    - Negro 6404 (pseudogén LOC131401874): −1 en el codón 72 y +4 en el 106; entre ambos, 34 codones fuera de marco.
    - Sumatra 14879: +1 en el codón 30 y −1 en el 82. Sumatra 5688: 5 cambios de marco y una parada.
  - Las 2 copias codificantes de RefSeq del negro salen en TOGA como «pérdida incierta» (LOC131394634 = 1202) y
    entre las 13 ortólogas (ACTL9_131403613 = 96, que lleva la lesión compartida).
  - **Sobre la secuencia de las 49 proyecciones con locus, ninguna copia de rinoceronte tiene el marco completo.**
    Las tres que alinean sin cambios de marco son parciales: el ensamblaje tiene un hueco de N (negro HLdicBic1,
    residuos 1-238; blanco cerSim1, residuos 1-79) o el alineamiento es de 50-55 residuos.
  - **El tapir conserva una sola copia intacta**: *Tapirus indicus* (HLtapInd1, ortóloga 1:1, sin mutaciones, B1
    entera) y *T. terrestris* (HLtapTer1, con el marco completo aunque TOGA la clasifica como proyección paráloga).
    La amplificación y la degradación son propias de los rinocerontes (en *Equus* hubo otra amplificación, con copias
    intactas).
  - **Reparto de la lesión del residuo 36** (`tramo_res25_45.txt`): el tramo de 4 nt de más está en la copia de la
    matriz y en 3 copias del negro (96 = ACTL9_131403613 de RefSeq, 3701 y 3675). No aparece en las 12 copias de Sumatra, que
    tienen otras lesiones, muchas compartidas entre ellas (−1 nt hacia los codones 69, 82 y 361).
  - Así que *ACTL9* intacto falta tanto en Dicerotini (*Ceratotherium*, *Diceros*) como en Rhinocerotini
    (*Dicerorhinus*), con lesiones distintas en cada linaje. El rinoceronte indio no se puede valorar (TOGA: faltante,
    ensamblaje de DNA Zoo).
  - Límites: el ensamblaje de Sumatra es de lecturas cortas. LOC131394634 del negro (+1 nt tras el residuo 368, una
    G de más en `GGG`) es la copia menos dañada de todos los rinocerontes, y su lesión solo se ve en un ensamblaje
    (en HLdicBic1 un hueco corta esa copia en el residuo 238). Confirmarla pediría lecturas de otro individuo; no
    afecta a la matriz, que lleva el rinoceronte blanco.
- **Conclusión:** la secuencia de *ACTL9* del rinoceronte en la matriz es la de un pseudogén de los rinocerontes
  africanos, no un error de ensamblaje. Ningún rinoceronte con datos conserva una copia con el marco completo. Si se mantiene, su rama mezcla deriva sin restricción con selección.
  **Recomendación: sacarla (hueco en *ACTL9*)**, igual que en la sección 12. Decide el usuario.

## 14. *ACTL9*: caballo B1 dentro, rinoceronte fuera (13 de diciembre de 2026)

Decisión del usuario tras las secciones 10-13. Guion a30c (`a30c_actl9_instalar.py`).
- **Caballo:** copia B1, LOC100064420 (`XM_014741620.3` / `XP_014597106.3`, 416 aa).
  - El CDS (1251 nt con la parada) se encadena sin diferencias y en una pieza sobre NC_091690.1 (TB-T2T) desde
    54,995,657, el mismo inicio que dio a27. Su traducción es idéntica a la proteína de RefSeq.
  - CDS, proteína y locus en `huecos/actl9_B1/`.
- **Rinoceronte:** fuera de *ACTL9*, con procedencia «AUSENTE» y el motivo (secciones 12 y 13).
- *ACTL9* sigue con 32 taxones. Se realineó con a09; `a09_mafft_wsl.sh` solo rehace los alineamientos que faltan,
  así que solo se borró el de *ACTL9*.
  - Columnas: 508 → 455 (desaparece la cola de 53 residuos del rinoceronte, que había perdido su parada). Columnas
    filtradas: 415, igual que antes. La matriz sigue en **17 380 codones**.
  - El barrido de a09 no marca ningún tramo de *ACTL9*.
  - Se repitieron a10 y `marco_gato` de a25.
  - Los otros 20 genes, `tramos_marco.csv` y `tramos_aberrantes.csv` salen idénticos (md5 frente a una copia previa).
  - Identidad del caballo B1 con los demás en el alineamiento filtrado: 0.75 (pangolín) a 0.84 (cerdo).
- Árbol de gen, concatenado, selección y a26 con el *ACTL9* nuevo: repetidos en a32 (sección 16).

## 15. Contraste con su genoma de los 10 taxones restantes (13 de diciembre de 2026)

Cierra la laguna de la sección 12. Guion a31 (`a31_genoma_restantes.py`); salidas en `locus_restantes/`
(`contraste_restantes.csv`, `diferencias_restantes.csv`) y `seleccion/correcciones_restantes.csv`.
- **Qué se contrasta:** las 210 secuencias de la matriz (21 genes × 10 taxones), con el criterio de a05 y a24
  (encadenado exacto del CDS; coincide si no queda ninguna diferencia).
  - 168 modelos RefSeq: *Homo*, *Mus*, *Capra*, *Ovis* y *Tursiops* (accesiones de `tablas/OE1_procedencia_294.csv`
    del OE1, solo lectura) y *Bos indicus*, *B. grunniens* y *Bubalus* (`seleccion/seleccion_isoformas.csv` de la
    ampliación previa; *WBP2NL* del yak, `XP_086260487.1`, el instalado por a25).
  - Cada CDS se encadena sobre el locus de su gen (FASTA_GENE de NCBI Datasets, 168 GeneID); si el gen tiene varios
    loci, se toma el de menos diferencias. La proteína de la matriz se compara además con la vigente en RefSeq.
  - 42 reconstrucciones de miniprot de los dos bisontes: el CDS se encadena sobre la región de su alineamiento
    (±5 kb), leída del ensamblaje local (`../genomas/`) con su `.fai`.
- **Resultado: 208 de 210 coinciden base a base.** Las 42 de los bisontes, todas.
- **Difieren 2:**
  - ***FBXO43* de *Capra*** (`XP_017913572.1`, LOW QUALITY PROTEIN, «frameshifts :: corrected 1 indel»; anotación
    de 2016 sobre ARS1, la única del gen). El genoma tiene una T de más antes del donante del exón 4 (TACTGAT|GTAAG
    frente a ACTGAT del CDS): RefSeq quitó la base para conservar el marco. Se enmascaran los codones 198-201 (el sitio
    y sus vecinos), como en *Camelus ferus* (sección 7). Esas columnas tienen una ocupación de 9 de 33 y el filtro ya
    las excluía: **los filtrados de *FBXO43* no cambian**.
  - ***CDK1* de *Ovis*** (`NP_001135980.1`, del cDNA FJ422554.1). Dos bases sinónimas distintas del genoma (C385T en
    el codón 129, A477G en el 159). Se instalan las del genoma, como en *Bos* y *Sus* (sección 3): la proteína no
    cambia y el CDS corregido se encadena sin diferencias. **Cambian 2 bases del filtrado de codones de *CDK1***.
- Las correcciones se parchean en `final/`, `alineamientos/in/`, `prot.aln` y los filtrados sin realinear; a31
  comprueba que el hilado y el filtro de a09 reproducen los filtrados. Frente a una copia previa solo cambian las
  filas de esos dos taxones.
- Otras observaciones, sin cambios:
  - *ATP2A2* de *Capra*: la matriz tiene 1042 aa y la RefSeq vigente 997. Es el exón restituido en el OE1 («RefSeq +
    exón restituido»), y el CDS completo se encadena sin diferencias.
  - *WBP2NL* del yak: la matriz son los primeros 313 aa de los 322 del modelo, el corte de a25 (sección 8).
- La selección de *CDK1* (2 cambios sinónimos en el filtrado) se repitió en a32 (sección 16).

## 16. Repetición de árboles, selección y sustituciones de linaje (13 de diciembre de 2026)

Con visto bueno del usuario tras a31. Guiones `a32_repeticiones.py` (pasos `archivar`, `comparar`, `preparar` y
`diferencias`) y `a32_repeticiones_wsl.sh`. Lo anterior queda en `arboles/anterior_a32/`,
`piloto_seleccion/anterior_a32/` y `sustituciones/anterior_a32/`; la comparación completa, en
`piloto_seleccion/resultados/a32_antes_despues.csv`.
- **Genes repetidos:** *ACTL9* (a30c: caballo B1 dentro, rinoceronte fuera), *CCNB1*, *PLK1*, *PLCZ1* y *WBP2NL* (a24 y
  a25; *WBP2NL* ahora con el yak) y *CDK1* (a31). *FBXO43* no cambia en los filtrados y no se repite.
- **Árboles** (a11-a13; 1 min). Los 6 árboles de gen, el concatenado y gCF/sCF.
  - El concatenado nuevo tiene **la misma topología que T1** (RF = 0, paso `comparar`): codeml y RELAX siguen con el
    mismo árbol fijo.
  - Soportes: Perissodactyla + Ferae UFBoot 56 → 54, *Myotis* + Cetartiodactyla 76 → 74, alpaca + *Lama* 99 → 98.
    sCF cambia menos de 1 punto. gCF de Carnivora 90.5 → 95.2: el árbol de *ACTL9* une ahora perro y gato. Tabla
    actualizada en la sección 5.
  - Los contrastes de la sección 5b (ASTRAL, pruebas AU) son de los árboles de gen anteriores y no se repitieron.
- **codeml y RELAX** (`a17_piloto_wsl.sh` con `FASE=a32`; 19:16-21:59, 2 h 43 min). 84 análisis de codeml (14 por gen:
  M0, ramas_T1 ×2, CmC ×5, M2a_rel ×5, ramas_T4), con 8 procesos, y RELAX de los 6 genes, 4 trabajos de 4 hilos. Todo
  terminó bien. a18 rehízo el resumen de los 21 genes y los q de BH.
- **Las conclusiones no cambian.**
  - Las 4 pruebas CmC significativas (*STIM1*, *CDC20*, *WEE2*, *ATP2A2*; q = 0.016) y los RELAX de *WEE2*
    (k = 3.12, q = 0.0003) y *STIM1* (k = 0.45, q = 0.003) son idénticos: esos genes no se repitieron y sus p siguen
    siendo los más bajos.
  - Ningún gen repetido pasa q < 0.05. *WBP2NL* sigue siendo el siguiente en CmC (p = 0.025, q = 0.080).
  - En los 6 genes, los cambios en ω son pequeños salvo en dos CmC que ahora encuentran otro óptimo:
    - *CCNB1*: la clase divergente pasa del 58 % al 20 % de los sitios (ω2 0.29 / 0.64 / 0.77 en fondo / Camelidae /
      Bovidae); p = 0.17.
    - *CDK1*: la clase divergente pasa del 94 % al 5 % (ω2 0.38 en el fondo, ≈ 0 en camélidos y bóvidos); p = 0.40.
  - RELAX de los 6: k entre 0.26 (*WBP2NL*, p = 0.076) y 1.46 (*PLCZ1*). Los 17 genes que no están en la tabla de
    la sección 6b siguen con q ≥ 0.25 (el más bajo, *PLK1* y *WBP2NL*, 0.27).
  - Convergencia de codeml: los CmC con una sola réplica en el óptimo pasan de 7 a 4 (*ACTL7A*, *ACTL9*, *ITPR3* y
    *MARCKS*; en *ACTL9*, la siguiente queda a 1.4 unidades). Ninguno es significativo.
- **Sustituciones de linaje** (a26 sobre el concatenado nuevo). Solo cambia *ACTL9*; los otros 20 genes salen
  idénticos, probabilidades posteriores incluidas.
  - Troncal de Camelidae: 112 → **111** cambios firmes, fijados y exclusivos. En *ACTL9* 384 T>S la PP del nodo padre
    baja de 0.965 a 0.879.
  - Lamini: 21 → **19**. Dos residuos de *ACTL9* (columnas 38 y 103) aparecen ahora también en el caballo.
  - Cifras actualizadas en la sección 9.

## 17. Paso 8: el motivo PPxY de *WBP2NL* en los 33 taxones (13 de diciembre de 2026)

Guiones `a33_wbp2nl_ppxy.py` (pasos `descargar` y `leer`) y `a33_wbp2nl_ppxy_wsl.sh` (miniprot 0.18). Salidas en
`auditoria/wbp2nl_ppxy/`: `ppxy_33.csv`, `parientes.csv` (56 proteínas de félidos, suidos y pangolines en RefSeq),
`miniprot.csv` y `marco_normal_genoma.faa`. Criterio del OE1 (`scripts/fig_P1_tesis.py`, solo lectura): patrón
`PP.Y` sobre la proteína completa.

**Recuento** (copias de PPxY en la proteína de la matriz):

| Grupo | Copias | ¿PPxY en la primera repetición? |
|---|---|---|
| Camelidae (7) | **0** | no: GPPP**AG**YG en *Camelus*, GPPP**TA**YG en Lamini |
| Bovidae (8), Cervidae (2), *Giraffa*, *Moschus*, cetáceos (3), hipopótamo | 2 | sí (GPPPPGY, residuo 183 de *Bos*) |
| *Sus scrofa* | 6 | no (GPLPVGY) |
| *Phacochoerus* | 0 en el modelo; **5** en el genoma | no |
| *Homo* 1, *Mus* 6, *Equus* 1, *Ceratotherium* 1, *Canis* 1, *Myotis* 6 | 1-6 | no |
| *Felis catus* | 0 en el modelo; **2** en el genoma | no |
| *Manis javanica* | **0** (y *M. pentadactyla*, 0) | no |

- **Los camélidos son el único linaje de Cetartiodactyla sin PPxY**, como en el OE1, ahora con grupos externos:
  Suina tiene 5-6 copias y Cetruminantia 2. Fuera de Cetartiodactyla solo los pangolines carecen del motivo (las dos
  especies de RefSeq). Es una pérdida en la troncal de Camelidae y otra independiente en Pholidota.
- **El PPxY de la primera repetición (PPGY 183 de *Bos*) no es el ancestral**: solo lo tiene Cetruminantia. Los
  camélidos tienen ahí GPPPAGY, como el caballo; lo derivado es el PPPPGY de los cetruminantes. La comparación del OE1
  (camélidos frente a 7 cetartiodáctilos con el motivo) la leía como pérdida camélida en esa posición.
- **Gato y facóquero: su genoma codifica el marco normal.** Sus modelos de RefSeq leen la repetición C-terminal en otro
  marco (a10, sección 4), pero no por un error de ensamblaje:
  - Sobre el locus del gato (±10 kb), las isoformas en marco normal del tigre y del puma se alinean completas con
    miniprot, sin cambios de marco ni paradas (identidad 0.987 y 0.975); la traducción tiene 2 PPxY. Los félidos
    tienen en RefSeq las dos isoformas: 7 especies (puma, jaguarundí, leopardo, pantera nebulosa, guepardo,
    *Leopardus*, gato) tienen la del marco desplazado, y 34 modelos de *Panthera*, *Prionailurus*, *Herpailurus*,
    puma y lince la del marco normal, con 2 PPxY. En el gato, RefSeq solo anotó la desplazada.
  - Sobre el locus del facóquero, la proteína de *Sus* se alinea completa, sin cambios de marco (identidad 0.931); la
    traducción tiene 5 PPxY.
  - Los dos modelos usan otro sitio de empalme antes de la repetición. **Decisión del usuario:** se deja la región
    enmascarada en el filtrado (como estaba); las traducciones del genoma solo se usan para el recuento.
- **Lectura funcional, con prudencia.** La ausencia del motivo no dice por sí sola qué cambió en la función: en el
  ratón, el knockout de *Wbp2nl* es fértil (Satouh et al. 2015, doi:10.1095/biolreprod.115.131441), y su parálogo
  WBP2, con PPxY, se localiza igual y activa ovocitos (Hamilton et al. 2018, doi:10.1093/biolre/ioy156). Falta ver
  si los camélidos conservan el PPxY en WBP2 u otro parálogo: lo conservan (sección 19).
- **Cautela** (la del OE1): es una región repetitiva de baja complejidad, donde fallan ensamblajes y anotaciones. La
  sostiene que los 7 camélidos coinciden con su genoma (a24) y que el patrón es coherente entre familias.

## 18. Revisión por sitio de *CDC20* y *ATP2A2* (13 de diciembre de 2026)

`a20_sitios.py` acepta ahora los genes como argumentos y lee los codones de la entrada de codeml
(`entradas/<GEN>.phy`), avisando si la matriz cambió después. *STIM1* y *WEE2* dan los mismos CSV. Salida:
`piloto_seleccion/resultados/sitios/SITIOS_CDC20_ATP2A2.md` y un CSV por gen.
- ***CDC20* (CmC q = 0.016): la señal es difusa y se sostiene.**
  - 74 sitios aportan más de 0.1 al LRT (12.56); el primero, 0.76. Sin los dos primeros, 11.25 (p ≈ 0.004).
  - La clase divergente tiene ω ≈ 0.0001 en Bovidae frente a 0.16-0.17 en camélidos y en el fondo: **restricción
    más fuerte en Bovidae**, no un cambio en camélidos. Dentro de Bovidae hay 0.2 diferencias de aminoácido por par.
  - RELAX (k = 0.26, q = 0.22) se apoya en 4 sitios, todos con cambios de los camélidos: 487 N (S en todos los
    demás; *Lama guanicoe* S), 233 S (A), 409 S (P) y 39 V en *Camelus* (A).
  - Ninguna marca de calidad en los sitios principales.
- ***ATP2A2* (CmC q = 0.016): la señal es un artefacto de isoformas.**
  - La matriz mezcla SERCA2b (1042 aa; 25 taxones) y SERCA2a (997 aa; 7: *Bos indicus*, *Bubalus*, *Odocoileus*,
    perro, gato, pangolín y *Myotis*). Comparten los residuos 1-993 (…VARNYLEP); después cada isoforma tiene su exón.
  - Las columnas 996-997 del filtrado alinean el final de SERCA2a (LE) con residuos de SERCA2b (MP): no son homólogas.
  - **El codón 997 aporta 11.66 de un LRT de 11.59**; ningún otro pasa de 0.1. Sin él, el LRT es −0.17. En esa
    columna, 2 bóvidos (los de SERCA2a) tienen E y 6 P, y el modelo lo explica con ω muy alto en Bovidae.
  - Además, la corrida de *ATP2A2* es anterior a a24, que enmascaró 6 codones de *C. ferus* (630-632, 742-744); se
    omitió de la lista de repeticiones (a32). Esos codones aportan 0.05 al LRT.
  - **Decisión del usuario:** no se corrige la matriz ni se repite; *ATP2A2* queda como falso positivo documentado.
    Una corrección sería enmascarar los residuos 994-997 de SERCA2a en esos 7 taxones (el filtro quitaría esas
    columnas) y repetir *ATP2A2* (unas 2-2.5 h).
- **Comprobación del mismo problema en los demás genes:** las longitudes de *STIM1*, *CDC20* y *CDK1* son homogéneas;
  en *WEE2* solo *Odocoileus* es más corto (modelo parcial: huecos, no residuos de otra isoforma). Los demás genes con
  longitudes variables tienen las colas fuera del filtro de ocupación.

## 19. PPxY del parálogo *WBP2* (13 de diciembre de 2026)

Pregunta (a partir de Hamilton et al. 2018): sin PPxY en WBP2NL, ¿conservan los camélidos el motivo en WBP2?
Guiones `a34_wbp2_ppxy.py` (pasos `descargar`, `locus`, `regiones`, `leer`) y `a34_wbp2_ppxy_wsl.sh` (blastn 2.16.0 y
miniprot 0.18). Salidas en `auditoria/wbp2_ppxy/`: `wbp2_refseq.faa` y `busquedas.csv` (RefSeq), `wbp2_isoformas.csv`,
`wbp2_33.csv` y `lamini.csv`, más `lamini/` (locus de la alpaca, blastn, regiones y GFF de miniprot). Mismo criterio
que a33 (patrón `PP.Y` sobre la proteína completa).
- **RefSeq** (`WBP2[gene]` por especie; se descartan las cabeceras de WBP2NL): 29 de los 33 taxones tienen *WBP2*
  anotado, con 2-12 isoformas. **Los 29 tienen una isoforma con los mismos motivos** (la de 261 aa o una más larga
  con otro extremo N): PPGY (167), PPPY (197) y PPPPPYY (249-250). Este último da dos coincidencias solapadas del
  patrón, así que son 3 motivos y 4 coincidencias. Las isoformas cortas (216-239 aa) pierden el primero. Otras
  isoformas tienen otro extremo C: la 3 del ratón (225 aa, sin ninguno) y la X1 y X2 del ciervo rojo (311 y 266 aa,
  1-2); el ciervo rojo tiene también la de 261 aa con los 3.
- **Camélidos**: *C. ferus*, *C. dromedarius*, *C. bactrianus* y *V. pacos* (RefSeq) tienen los 3 motivos.
- **Lamini sin anotación** (vicuña, guanaco, llama). blastn (megablast) del locus de *WBP2* de la alpaca (NC_133002.1,
  gen 102536138, ±5 kb) contra su ensamblaje (bases del OE1, solo lectura). La región se eligió por el bloque de
  mayor bitscore, ±10 kb; en el ensamblaje cromosómico de la llama la suma por secuencia la ganaban repeticiones
  dispersas. Se extrajo del `.fna.gz` y se alineó con miniprot la isoforma X1 de la alpaca (XP_006220334.1):
  - *V. vicugna*: alineamiento completo, sin cambios de marco ni paradas; 3 motivos (difiere de la alpaca en P177T).
  - *L. glama*: igual en los dos ensamblajes (Fan 2020 y cromosómico); 3 motivos (K36R).
  - *L. guanicoe*: 1 cambio de marco y 1 parada justo en el exón del primer PPxY. En ~30 nt de ese exón (rico en
    GC), el guanaco tiene 5 diferencias y un indel de 1 nt (pierde el sitio donador), mientras que la llama, su
    pariente más cercano, es idéntica a la alpaca. Es el patrón de un error del ensamblaje de lecturas cortas, **no
    comprobado con lecturas**. Los otros dos motivos se conservan.
- *Bison bonasus* no tiene *WBP2* en RefSeq y no se buscó en su genoma: los otros 7 bóvidos tienen los 3 motivos.
- **Lectura.** La pérdida del PPxY en los camélidos es exclusiva de WBP2NL: su parálogo WBP2 lo conserva como el resto
  de mamíferos. Si WBP2 está en el espermatozoide camélido, como en el ratón (Hamilton et al. 2018), podría aportar el
  motivo; falta saber si se expresa en su testículo.

## Entornos

MAFFT 7.526 y blastn 2.16.0 (`~/micromamba/envs/anotacion`), miniprot 0.18-r281 (`envs/camelidos`), ASTER 1.25 (`envs/aster`), IQ-TREE 3.1.4, PAML 4.10.10 y HyPhy 2.5.103
(`bioinformatica_OE1/herramientas/iqtree-3.1.4-Linux`), Python 3.14 de Windows sin dependencias externas. WSL se llama
con `MSYS_NO_PATHCONV=1 wsl -e bash -lc '...'`.
