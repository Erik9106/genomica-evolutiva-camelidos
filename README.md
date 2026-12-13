# Señales evolutivas del linaje camélido en 21 genes codificantes: matriz de 33 taxones

Proyecto del curso de genómica evolutiva (diciembre de 2026).

**Pregunta.** ¿Qué cambios en 21 genes de la señalización de calcio y del ciclo celular del ovocito y el
espermatozoide son propios del linaje camélido? Para atribuir un cambio a la rama troncal de Camelidae (unos
60 Ma, sin otra familia viva de Tylopoda) hay que polarizarla con grupos externos cercanos. Por eso la matriz
reúne 25 cetartiodáctilos, 6 laurasiaterios externos y 2 euarcontoglires.

El cuaderno de laboratorio completo, con cada decisión y cada número, está en **[`LEEME.md`](LEEME.md)**.
El registro del piloto de selección está en
**[`piloto_seleccion/resultados/RESUMEN.md`](piloto_seleccion/resultados/RESUMEN.md)**.

## Qué hay en el repositorio

| Carpeta | Contenido |
|---|---|
| `scripts/` | Todos los guiones, numerados en el orden en que se ejecutan (`a01` a `a27`). Los `.py` corren en Python 3 sin dependencias externas; los `*_wsl.sh`, en Linux (WSL2) |
| `datos_ncbi/` | Descarga de NCBI Datasets (API REST v2): ortólogos, tabla de genes y paquete con proteína, CDS y locus |
| `base/` | Los 19 taxones de partida (14 del proyecto previo, con *Bos taurus* corregida contra su genoma, y 5 bóvidos) |
| `seleccion/` | Elección de isoforma, procedencia de cada secuencia y correcciones hechas desde el genoma |
| `locus/` | Contraste de cada secuencia con el locus de su propio genoma (miniprot y encadenado exacto del CDS) |
| `locus_camelidos/` | Contraste de las 147 secuencias de camélidos (del proyecto previo) con su genoma |
| `huecos/` | Los dos huecos de la matriz frente al genoma (*ACTL9* de caballo, *WBP2NL* del yak) y las copias de *ACTL9* en *Equus* (`copias/`) |
| `sustituciones/` | Paso 6: sustituciones de linaje polarizadas (reconstrucción ancestral de IQ-TREE y dominios de UniProt) |
| `reconstruccion/` | Genes reconstruidos desde el genoma cuando la anotación no los tenía o estaban mal |
| `final/` | Matriz final: proteína y CDS de 21 genes × 33 taxones |
| `alineamientos/` | MAFFT L-INS-i, hilado de codones, filtro de ocupación y control de tramos aberrantes y de marco |
| `arboles/` | 21 árboles por gen, concatenado por particiones, gCF/sCF y contrastes (ASTRAL, prueba AU) |
| `piloto_seleccion/` | Piloto de codeml y RELAX: entradas con sha256, archivos de control, salidas, registro de tiempos y resumen |

## Flujo de trabajo

1. **Datos** (`a01`-`a03`). Descarga de ortólogos RefSeq de NCBI y emparejamiento de proteína y CDS por traducción
   exacta.
2. **Isoforma** (`a04`). Se elige por coste de huecos frente a la matriz fija.
3. **Contraste con el genoma** (`a05`-`a08`). Cada secuencia se contrasta con su genoma: se enmascaran los indels
   añadidos por RefSeq, se instalan las bases del genoma en los `NP_` de cDNA antiguos y se reconstruye lo que
   falta.
4. **Alineamiento** (`a09`, `a10`). Quedan 17 380 codones tras el filtro.
5. **Árboles** (`a11`-`a13`). IQ-TREE 3.1.4 con ModelFinder, 1000 UFBoot y un hilo por árbol; concatenado con
   particiones (`-p`); factores de concordancia gCF y sCF (`--scfl`).
6. **Contrastes del árbol de especies** (`a14`-`a16`). ASTRAL-IV, wASTRAL, concatenado sin ITPR y prueba AU de
   cuatro topologías.
7. **Selección: piloto de 7 h, corrida completa, revisión de sitios y pruebas de sensibilidad** (`a17`-`a23`).
   - codeml: M0, modelo de rama con las troncales de Camelidae y Bovidae, modelo C de clados frente a M2a_rel, y
     sensibilidad a la topología.
   - RELAX: Camelidae frente a Bovidae, MH+SRV, 20 puntos de partida.
8. **Contraste de los camélidos con su genoma** (`a24`). Las 147 secuencias de camélidos vienen del proyecto previo:
   83 modelos RefSeq contra su locus y 64 reconstrucciones contra su ensamblaje (blastn y encadenado exacto).
9. **Huecos de la matriz** (`a25`, `a27`). *WBP2NL* del yak entra. En *ACTL9* de caballo, el modelo usado es una
   copia degradada; *Equus* tiene otras copias intactas (`a27`).
10. **Sustituciones de linaje** (`a26`). Criterio estricto y reconstrucción ancestral (IQ-TREE, árbol T1), con los
    grupos externos de Laurasiatheria.

## Resultados principales hasta ahora

- **El contraste con el genoma importa.** 7 de 12 secuencias `NP_` de *Sus scrofa* llevan bases que no están en
  su ensamblaje nuevo (GCF_054392235.1), y 7 de los 8 residuos afectados no los tiene ningún otro taxón. Es el
  mismo patrón de error de cDNA antiguo que se encontró en *Bos taurus*.
- **Camélidos frente a su genoma** (`a24`, `LEEME.md` sección 7): 141 de 147 secuencias coinciden base a base.
  - Difieren 6, todas de *Camelus*. Tres son modelos de *C. ferus* que RefSeq compensó por indels de su ensamblaje:
    se enmascaran los codones, y en *CCNB1* eso quita un residuo falso (A31).
  - Las otras tres vienen de dos exones restituidos en el proyecto previo. En *PLCZ1* de *C. ferus* y
    *C. dromedarius* faltaba un codón del genoma (Val360), que se instala; en *WBP2NL* de *C. ferus* se enmascara una
    base saltada.
  - *STIM1* y *WEE2* no cambian, y la selección no se repite.
- **Huecos** (`a25`, `LEEME.md` sección 8): el modelo de *WBP2NL* del yak leía a través de su parada propia; con
  313 aa entra en la matriz. En *ACTL9*, el modelo del caballo (LOC100064595) es una copia degradada, con
  lesiones que comparten los équidos.
- ***ACTL9* en *Equus*** (`a27`, `LEEME.md` sección 10; corrige a `a25`): el gen no se perdió.
  - Está amplificado en tándem: el caballo tiene dos copias con ORF intacto de 416 aa (LOC100064420 y LOC111774307),
    y el burro seis.
  - Su identidad con el rinoceronte es de 0.84-0.86.
  - Ensembl anota esas copias como codificantes y la degradada como pseudogén.
  - No hay literatura sobre *ACTL9* en équidos.
  - Queda por elegir con qué copia se rellena el hueco.
- **Sustituciones de linaje con los grupos externos** (`a26`, `LEEME.md` sección 9):
  - 74 de las 75 sustituciones de Camelidae de la matriz de 23 siguen siendo cambios en la troncal de los camélidos
    (PP ≥ 0.9). En 49, ningún otro de los 33 taxones tiene el residuo derivado; en 25 hay convergencia en algún grupo
    externo.
  - La reconstrucción ancestral da 112 cambios fijados y exclusivos en la troncal de Camelidae (43 radicales), sobre
    todo en *FBXO43*, *PLCZ1*, *WBP2NL* e *ITPR2*.
  - 82 de las 88 de Bovidae eran cambios de Pecora: los comparten los rumiantes no bóvidos, que la matriz de 23 no
    tenía.
- **El árbol de especies dentro de Cetartiodactyla es idéntico** con los cinco métodos: concatenado, concatenado
  sin ITPR y las tres variantes de ASTRAL. Solo cambia la posición de *Myotis*, que está en la zona anómala de
  Laurasiatheria y no afecta a las ramas que se prueban.
- **Alpaca + *Lama*** probablemente refleja la introgresión de llama en la alpaca, no la historia de las especies.
  Las sustituciones dentro de Lamini deben leerse con cautela.
- **Selección (piloto de 7 h y corrida completa; 294 análisis de codeml y 21 genes de RELAX).**
  - Modelo de rama (troncales de Camelidae y Bovidae): ningún gen pasa q < 0.05.
  - Modelo C de clados frente a M2a_rel: *STIM1*, *CDC20*, *WEE2* y *ATP2A2* con q = 0.016. El óptimo se repite en
    varias de las 5 réplicas. El de *ATP2A2* descansa en el 0.2 % de los sitios.
  - RELAX (Camelidae frente a Bovidae): *WEE2* (k = 3.1, q = 0.0003) y *STIM1* (k = 0.45, q = 0.003).
  - **Revisión de los sitios** (`a20`, `piloto_seleccion/resultados/sitios/SITIOS.md`):
    - *STIM1*: la señal es frágil. Los dos sitios que más pesan los comparten solo la alpaca y la llama, el patrón de
      la introgresión; sin ellos, el LRT de CmC deja de ser significativo (p ≈ 0.07).
    - *WEE2*: la señal es difusa y no viene de los camélidos sino de los bóvidos, que acumulan cambios de aminoácido
      en varios linajes (cociente de aminoácido / sinónimas de 1.67 dentro de Bovidae, frente a 0.26 en camélidos).
    - Ninguna secuencia muestra la huella de error de los NP_ de *Bos* y *Sus*.
  - **Pruebas de sensibilidad** (`a21`-`a23`, `piloto_seleccion/resultados/sensibilidad/SENSIBILIDAD.md`):
    - *STIM1* sin la alpaca: CmC sigue significativo (LRT 8.5, p = 0.015) y RELAX también (k = 0.50, p = 0.0009),
      pero el ω de los camélidos en la clase divergente baja de 1.16 a 0.65. Queda una restricción algo más relajada
      en camélidos que en bóvidos, sin apoyo para selección positiva.
    - *WEE2*: RELAX con Bovidae frente a los demás rumiantes da k = 0.46 (p = 0.014): la relajación está en Bovidae.
      aBSREL solo marca la troncal de Bovidae (7 cambios no sinónimos, 0 sinónimos), con un LRT de 40, pero el modelo
      A de rama-sitio de codeml (`a23`) no lo confirma (LRT 1.5, p = 0.22). Queda una relajación repartida por Bovidae,
      sin selección positiva robusta.
  - Detalle y cautelas en `LEEME.md` (secciones 6, 6b, 6c y 6d) y en `piloto_seleccion/resultados/RESUMEN.md`.

## Cómo comprobarlo

- **Entradas del piloto.** `piloto_seleccion/entradas/sha256.txt` tiene la huella de cada alineamiento y árbol
  usado:
  ```bash
  cd piloto_seleccion && sha256sum -c entradas/sha256.txt
  ```
- **Registro de ejecución.**
  - `piloto_seleccion/registro/codeml.tsv` y `relax.tsv`: inicio, fin, segundos y estado de cada análisis.
  - `registro/entorno.txt`: máquina, versiones y huella del binario de codeml, para el piloto y para la corrida
    completa ("fase: completa").
  - `registro/consola.txt`: salida de consola.
- **Recalcular las pruebas** desde las salidas sin volver a correr nada:
  ```bash
  python scripts/a18_resumir_piloto.py
  ```
- **Rehacer un análisis**: cada carpeta `piloto_seleccion/codeml/<GEN>/<modelo>_r<k>/` contiene el `codeml.ctl`
  exacto; se corre con `codeml codeml.ctl` desde esa carpeta.
- **Rehacer los pasos 1 a 6**: ejecutar los guiones en orden.
  - Antes, descomprimir `unzip datos_ncbi/paquete.zip -d datos_ncbi`.
  - `a01` y `a03` leen secuencias del proyecto previo, que no forma parte de este repositorio. Sus productos ya
    están en `datos_ncbi/` y `base/`, con la procedencia en `seleccion/base_procedencia.csv`.
  - Los genomas completos (11 GB) no se incluyen: el contraste usa los loci de `locus/pares/`.
- **Notas sobre los registros.**
  - Los archivos `.log` de IQ-TREE y el `entorno.txt` muestran las rutas absolutas de la máquina donde se
    corrieron.
  - Los guiones `*_wsl.sh` resuelven sus rutas a partir de su propia ubicación. Esperan los programas en
    `../../herramientas/` (la carpeta del proyecto que contiene este repositorio) o en las variables `CODEML`,
    `HYPHY` y `BASE`.

## Programas

| Programa | Versión | Uso |
|---|---|---|
| NCBI Datasets REST API y E-utilities | v2 | descarga |
| BLAST+ (blastn) | 2.16.0 | localizar las reconstrucciones de camélidos en su ensamblaje |
| UniProt REST | consulta del 13-12-2026 | dominios de las proteínas humanas |
| miniprot | 0.18-r281 | alineamiento proteína-genoma |
| MAFFT | 7.526 | L-INS-i |
| IQ-TREE | 3.1.4 | árboles, concordancia, prueba AU y reconstrucción ancestral |
| ASTER (astral4, wastral) | 1.25 | árbol de especies por cuartetos |
| PAML (codeml) | 4.10.10 | modelos de codones |
| HyPhy | 2.5.103 | RELAX |
| Python | 3.14 (Windows) | guiones, solo biblioteca estándar |

Máquina: AMD Ryzen 9 9900X (24 hilos), WSL2 con 15 GB de RAM.

## Referencias de los métodos

- Minh et al. 2020, factores de concordancia: doi:10.1093/molbev/msaa106. Mo et al. 2023, `--scfl`:
  doi:10.1093/bioinformatics/btac741.
- Kainer y Lanfear 2015, particiones: doi:10.1093/molbev/msv026. Duchêne et al. 2020, longitudes proporcionales
  entre particiones: doi:10.1093/molbev/msz291.
- Zhang et al. 2018, ASTRAL-III: doi:10.1186/s12859-018-2129-y. Shen et al. 2017, nodos que dependen de pocos
  genes: doi:10.1038/s41559-017-0126.
- Mendes y Hahn 2016, discordancia y tasas aparentes (SPILS): doi:10.1093/sysbio/syw018. Hahn y Nakhleh 2016,
  hemiplasia: doi:10.1111/evo.12832. Hibbins et al. 2020: doi:10.7554/eLife.63753.
- Wertheim et al. 2015, RELAX: doi:10.1093/molbev/msu400. Lucaci et al. 2021, sustituciones múltiples:
  doi:10.1371/journal.pone.0248337. Venkat et al. 2018: doi:10.1038/s41559-018-0584-5.
- Bielawski y Yang 2004, modelo C de clados: doi:10.1007/s00239-004-2597-8. Weadick y Chang 2012, M2a_rel:
  doi:10.1093/molbev/msr311.
- Foley et al. 2023, filogenia de mamíferos placentarios: doi:10.1126/science.abl8189. Doronina et al. 2017,
  doi:10.1101/gr.210948.116; 2022, doi:10.3390/genes13050766.
- Kadwell et al. 2001, origen de la alpaca: doi:10.1098/rspb.2001.1774. Pallotti et al. 2023, introgresión en
  camélidos sudamericanos: doi:10.1186/s12864-023-09547-3.
