# ¿Qué tienen de propio los camélidos en los genes que activan el óvulo?

Señales evolutivas del linaje camélido en 21 genes de la fecundación, con una matriz de 33 mamíferos.
Proyecto del curso de genómica evolutiva (diciembre de 2026).

> **En una frase.** Los camélidos conservan la maquinaria que activa el óvulo. Lo que tienen de propio son unos 110
> cambios puntuales de aminoácido y la pérdida de un motivo de unión en la proteína espermática WBP2NL, no un cambio
> en la presión de selección: las cuatro señales de selección que aparecieron se explican por los bóvidos, por una
> relajación leve o por un error de alineamiento.

**El planteamiento en cuatro pasos**

- **Situación.** En la fecundación, el espermatozoide desencadena en el óvulo una serie de oscilaciones de calcio
  que lo sacan de su arresto y ponen en marcha el desarrollo. Este proyecto estudia 21 genes de esa cadena, desde el
  disparador del espermatozoide hasta la salida del ciclo celular. Un proyecto previo comparó esos genes en
  camélidos y bóvidos y encontró candidatos a cambios propios de los camélidos.
- **Complicación.** Comparar solo con bóvidos no permite saber de qué lado ocurrió un cambio: si camélidos y vacas
  difieren, el cambio pudo ser de cualquiera de los dos. Además, las secuencias de las bases de datos públicas tienen
  errores que imitan cambios evolutivos.
- **Pregunta.** ¿Qué cambios en esos 21 genes son de verdad propios del linaje camélido, y alguno indica que la
  selección natural actuó de forma distinta sobre él?
- **Respuesta.** Hay cambios propios, pero son pocos y puntuales; no hay indicios de selección positiva en los
  camélidos. Para llegar ahí hizo falta comparar con 26 especies no camélidas (el proyecto previo usaba 7) y revisar
  cada secuencia contra su genoma.

El cuaderno de laboratorio completo, con cada decisión y cada número, está en **[`LEEME.md`](LEEME.md)**.

---

## E · Para quién es este texto

Está escrito para alguien con nociones básicas de biología molecular (qué es un gen, una proteína, una mutación) que
no trabaja en evolución molecular. Las ideas que hacen falta:

| Término | Qué significa aquí |
|---|---|
| **Ortólogos** | El mismo gen en especies distintas, heredado de un antepasado común. |
| **CDS** | La parte de un gen que se traduce a proteína, leída de tres en tres bases (codones). |
| **Cambio sinónimo / no sinónimo** | Una mutación que no cambia el aminoácido / que sí lo cambia. |
| **ω (dN/dS)** | Cociente entre cambios no sinónimos y sinónimos. ω < 1: la proteína está **restringida** (los cambios se eliminan); ω ≈ 1: cambia sin freno (**relajación**); ω > 1: los cambios se favorecen (**selección positiva**). |
| **Rama troncal** | El tramo del árbol entre el antepasado común de los camélidos y el de los camélidos con el resto: donde ocurrió lo que todos los camélidos comparten. |
| **Grupo externo** | Especies fuera del grupo estudiado que permiten saber cuál era el estado antiguo de un carácter (**polarizar**). |
| **Isoforma** | Versión de una proteína que sale del mismo gen con otro corte y empalme del ARN. |
| **Cambio de marco** | Una inserción o deleción que desplaza la lectura de los codones y cambia toda la proteína a partir de ahí. |
| **Pseudogén** | Copia de un gen que ya no produce una proteína funcional. |

**Los 21 genes, por su papel en la activación del óvulo:**

| Módulo | Genes | Qué hacen |
|---|---|---|
| Disparador del espermatozoide | *PLCZ1*, *WBP2NL*, *ACTL7A*, *ACTL9* | PLCζ inicia las oscilaciones de calcio; WBP2NL (PAWP) es un disparador alternativo propuesto y discutido; ACTL7A y ACTL9 forman parte de la estructura de la cabeza del espermatozoide |
| Generación de la señal | *ITPR1*, *ITPR2*, *ITPR3* | Canales que liberan calcio desde el retículo endoplásmico |
| Sostén de la señal | *STIM1*, *ORAI1*, *STIMATE* | Rellenan los depósitos de calcio desde el exterior de la célula |
| Retorno al nivel basal | *ATP2A2*, *ATP2B1* | Bombas que retiran el calcio del citoplasma |
| Modulación y lectura | *CALM1*, *MARCKS*, *CAMK2G* | Traducen la frecuencia de las oscilaciones en señales para la célula |
| Salida del arresto | *CCNB1*, *CDK1*, *CDC20*, *FBXO43*, *WEE2*, *PLK1* | Desmontan el freno del ciclo celular del óvulo |

## P · Por qué los camélidos y por qué tantas especies

**Los camélidos son una rama aislada y antigua de los mamíferos con pezuña.** Dromedarios, camellos, llamas, alpacas,
guanacos y vicuñas son lo único que queda de un linaje (Tylopoda) que se separó del resto de los artiodáctilos hace
unos 60 millones de años. No hay otra familia viva en ese linaje, así que todo lo que los camélidos tienen en común se
acumuló en una única rama troncal muy larga. Además son ganado importante en los Andes y en las zonas áridas, y su
reproducción tiene particularidades (ovulación inducida por el apareamiento).

**Para atribuir un cambio a esa rama hay que mirar fuera de ella.** Si un aminoácido de los camélidos difiere del de
la vaca, puede que el cambio esté en la vaca. Por eso la matriz reúne:

- 7 camélidos y 18 cetartiodáctilos más (bóvidos, ciervos, jirafa, cetáceos, hipopótamo, cerdos);
- 6 mamíferos externos cercanos (caballo, rinoceronte, perro, gato, pangolín y murciélago);
- 2 externos lejanos (humano y ratón).

**La pregunta precisa:** en estos 21 genes, ¿qué sustituciones de aminoácido ocurrieron en la rama troncal de los
camélidos, qué elementos funcionales ganaron o perdieron, y cambió en ellos la intensidad de la selección (más
restricción, relajación o selección positiva) en comparación con los bóvidos?

## I · Lo que encontramos

### 1. Los camélidos tienen cambios propios, pero son puntuales

- **Unos 111 cambios de aminoácido fijados y exclusivos** en la rama troncal de los camélidos: todos los camélidos
  los tienen y ninguna de las otras 26 especies. 43 son radicales (cambian mucho las propiedades del aminoácido). Se
  concentran en *FBXO43* (26), *PLCZ1* (12), *WBP2NL* (11) e *ITPR2* (10). Se obtuvieron reconstruyendo las secuencias
  ancestrales sobre el árbol.
- **Los camélidos son los únicos artiodáctilos sin el motivo PPxY en WBP2NL.** Es una secuencia corta (prolina,
  prolina, cualquier aminoácido, tirosina) que se une a dominios WW de otras proteínas. En los ensayos en ovocitos
  de cerdo, un péptido con el PPxY de WBP2NL bloqueó la activación (Wu et al. 2007).
  - El cerdo y el facóquero tienen 6 y 5 copias; rumiantes, cetáceos e hipopótamo, 2. Los 7 camélidos, 0.
  - Fuera de los artiodáctilos solo los pangolines carecen del motivo: es una pérdida independiente.
  - Una de las copias de los rumiantes, que parecía la que los camélidos habían perdido, resultó ser una ganancia
    de los rumiantes y cetáceos: los camélidos conservan ahí el estado antiguo, como el caballo.
  - **El parálogo WBP2 sí conserva sus tres PPxY en los camélidos**, como en los demás mamíferos de la matriz
    (RefSeq y, en vicuña y llama, el genoma). La pérdida afecta solo a WBP2NL.
- **Los grupos externos cambian la lectura del proyecto previo.** De 75 cambios «camélidos» del proyecto previo, 73 se
  sostienen. En cambio, de 88 cambios «bóvidos», 82 eran en realidad de todos los pécoros (bóvidos, ciervos, jirafa y
  almizclero): solo parecían bóvidos porque faltaban los demás pécoros en la comparación.

### 2. No hay indicios de selección positiva en los camélidos

Los modelos de codones de codeml y RELAX dieron cuatro genes significativos. Al revisarlos sitio por sitio y con
pruebas de sensibilidad, ninguno apunta a selección positiva en los camélidos:

| Gen | Qué parecía | Qué es |
|---|---|---|
| *STIM1* | Selección diferente en camélidos | **Relajación leve** de la restricción en camélidos (RELAX k ≈ 0.5). Se mantiene al quitar la alpaca, pero el ω de los camélidos baja de 1.16 a 0.65: no es selección positiva |
| *WEE2* | Restricción más fuerte en camélidos | **Relajación en los bóvidos**: comparados con los demás rumiantes, los bóvidos acumulan cambios (k = 0.46) |
| *CDC20* | Diferencia entre grupos | **Más restricción en los bóvidos**, repartida por toda la proteína |
| *ATP2A2* | Señal en un 0.2 % de los sitios | **Artefacto**: toda la señal sale de un solo codón que enfrenta el final de dos isoformas distintas de la proteína |

El modelo que busca un cambio de ω en la rama troncal no da ningún gen.

### 3. La calidad de las secuencias decide la respuesta

Cada una de las 692 secuencias se contrastó con el genoma de su especie (21 × 33, menos un hueco). Aparecieron
errores que, sin esa revisión, se habrían leído como evolución:

- **cDNA antiguos** con bases que no están en el genoma: 7 de 12 secuencias de cerdo, varias de vaca y una de oveja.
  Casi todos los aminoácidos afectados no los tenía ninguna otra especie, que es justo lo que parece un cambio de
  linaje.
- **Modelos automáticos que compensan errores del ensamblaje** (camello salvaje, cabra), y uno que leía de largo un
  codón de parada (yak).
- **Copias y pseudogenes tomados por el gen.** El modelo de *ACTL9* del caballo era una copia degradada. El caballo
  tiene varias copias, tres de ellas se transcriben en el testículo, y ahora la matriz usa una intacta. En el
  rinoceronte, todas las copias son pseudogenes, con una lesión compartida con el rinoceronte negro, así que se dejó
  fuera.
- **Isoformas mezcladas**: el falso positivo de *ATP2A2* (tabla anterior).

### 4. El árbol de especies es sólido donde importa

Dentro de los artiodáctilos, el árbol es el mismo con cinco métodos distintos (concatenado, concatenado sin los
genes más largos y tres variantes de ASTRAL): los camélidos son el grupo hermano del resto. Solo se mueve el
murciélago, que no afecta a las ramas estudiadas. La alpaca aparece junto a las llamas en vez de junto a la vicuña,
la huella conocida del cruce histórico entre llamas y alpacas.

## C · Qué significa y qué queda abierto

**Para la biología de los camélidos.** La activación del óvulo es una maquinaria muy conservada, y en los camélidos
también. Sus cambios propios son sustituciones puntuales en unas pocas proteínas, no un cambio de régimen selectivo.
El hallazgo más llamativo es la ausencia del PPxY en WBP2NL, pero su consecuencia funcional no se puede deducir de
la secuencia. En el ratón, eliminar *Wbp2nl* no afecta a la fertilidad (Satouh et al. 2015), y su parálogo WBP2,
que conserva el PPxY, está en el mismo lugar del espermatozoide y también activa el ovocito (Hamilton et al. 2018).
En los camélidos, WBP2 conserva sus tres PPxY, igual que en el resto de mamíferos. Así que, si el motivo es
necesario para activar el óvulo, el espermatozoide camélido podría aportarlo a través de WBP2. Falta saber si WBP2
se expresa en el testículo y está en el espermatozoide de los camélidos.

**Para el método.** Tres lecciones generales:

1. Sin grupos externos cercanos, los cambios «de linaje» se atribuyen mal: la mayoría de los «bóvidos» eran de
   todos los pécoros.
2. Las secuencias públicas hay que contrastarlas con su genoma antes de analizarlas.
3. Una señal estadística que descansa en uno o dos sitios hay que mirarla en el alineamiento antes de creerla.

**Límites.**

- Son 21 genes elegidos de antemano: la corrección por pruebas múltiples vale solo dentro de este conjunto.
- La rama troncal de los camélidos se polariza con grupos externos lejanos, porque no queda ningún pariente vivo.
- El cruce entre llamas y alpacas afecta a las ramas internas de los camélidos sudamericanos.
- No se hicieron modelos estructurales de las proteínas: la posición de los cambios en los dominios sale de UniProt.

**Preguntas abiertas para la discusión.**

- ¿Está WBP2 en el espermatozoide de los camélidos, como en el ratón? Se podría ver en datos de RNA-seq de testículo
  o con inmunolocalización.
- ¿Tiene consecuencias funcionales la falta del PPxY en WBP2NL? Se podría probar si la WBP2NL de camélido se une a
  proteínas con dominio WW.
- ¿Afectan a la función los 26 cambios de *FBXO43* (EMI2, el freno del ciclo celular del óvulo) y los 12 de
  *PLCZ1*?
- ¿Tiene algún correlato fisiológico la relajación leve de *STIM1* en los camélidos?
- *ATP2A2* podría corregirse (quitar los residuos propios de cada isoforma) y repetirse para confirmar que no queda
  señal; la estimación es de 2-2.5 h.

---

## Anexo técnico

### Qué hay en el repositorio

| Carpeta | Contenido |
|---|---|
| `scripts/` | Todos los guiones, numerados en el orden en que se ejecutan (`a01` a `a34`). Los `.py` corren en Python 3 sin dependencias externas; los `*_wsl.sh`, en Linux (WSL2) |
| `datos_ncbi/` | Descarga de NCBI Datasets (API REST v2): ortólogos, tabla de genes y paquete con proteína, CDS y locus |
| `base/` | Los 19 taxones de partida (14 del proyecto previo, con *Bos taurus* corregida contra su genoma, y 5 bóvidos) |
| `seleccion/` | Elección de isoforma, procedencia de cada secuencia y correcciones hechas desde el genoma |
| `locus/` | Contraste de cada secuencia con el locus de su propio genoma (miniprot y encadenado exacto del CDS) |
| `locus_camelidos/` | Contraste de las 147 secuencias de camélidos (del proyecto previo) con su genoma |
| `locus_restantes/` | Contraste con su genoma de las 210 secuencias de los otros 10 taxones de partida (`a31`) |
| `huecos/` | Los dos huecos de la matriz frente al genoma (*ACTL9* de caballo, *WBP2NL* del yak), las copias de *ACTL9* en *Equus* (`copias/`) y la copia B1 instalada (`actl9_B1/`) |
| `auditoria/` | Revisión de copias (`a29`), *ACTL9* de los perisodáctilos (`a30`, `a30b`), motivo PPxY de *WBP2NL* (`a33`) y de su parálogo *WBP2* (`a34`) |
| `sustituciones/` | Sustituciones de linaje polarizadas (reconstrucción ancestral de IQ-TREE y dominios de UniProt) |
| `reconstruccion/` | Genes reconstruidos desde el genoma cuando la anotación no los tenía o estaban mal |
| `final/` | Matriz final: proteína y CDS de 21 genes × 33 taxones |
| `alineamientos/` | MAFFT L-INS-i, hilado de codones, filtro de ocupación y control de tramos aberrantes y de marco |
| `arboles/` | 21 árboles por gen, concatenado por particiones, gCF/sCF y contrastes (ASTRAL, prueba AU) |
| `piloto_seleccion/` | codeml y RELAX: entradas con sha256, archivos de control, salidas, registro de tiempos, resúmenes y revisión por sitio. El registro está en [`piloto_seleccion/resultados/RESUMEN.md`](piloto_seleccion/resultados/RESUMEN.md) |

Las carpetas `anterior_a32/` guardan los resultados previos a la repetición de `a32`.

### Flujo de trabajo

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
   Las 210 de los otros 10 taxones de partida (*Homo*, *Mus*, *Capra*, *Ovis*, *Tursiops* y 5 bóvidos), con `a31`.
9. **Huecos de la matriz** (`a25`, `a27`-`a30c`). *WBP2NL* del yak entra. En *ACTL9* de caballo, el modelo usado es
   una copia degradada; *Equus* tiene otras copias intactas (`a27`). Desde `a30c`, *ACTL9* lleva la copia B1 del
   caballo y el rinoceronte queda fuera: ninguna de sus copias tiene el marco completo (`a29`, `a30`, `a30b`).
10. **Sustituciones de linaje** (`a26`). Criterio estricto y reconstrucción ancestral (IQ-TREE, árbol T1), con los
    grupos externos de Laurasiatheria.
11. **Repetición tras las correcciones** (`a32`). Árboles, codeml, RELAX y `a26` de los genes que cambiaron.
12. **Motivo PPxY de *WBP2NL*** (`a33`) y **revisión por sitio de *CDC20* y *ATP2A2*** (`a20` con argumentos).
13. **PPxY del parálogo *WBP2*** (`a34`). RefSeq de los 33 taxones; en los Lamini sin anotación, blastn del locus de la
    alpaca contra su ensamblaje y miniprot.

### Resultados en detalle

- **El contraste con el genoma importa.** 7 de 12 secuencias `NP_` de *Sus scrofa* llevan bases que no están en
  su ensamblaje nuevo (GCF_054392235.1), y 7 de los 8 residuos afectados no los tiene ningún otro taxón. Es el
  mismo patrón de error de cDNA antiguo que se encontró en *Bos taurus*.
- **Camélidos frente a su genoma** (`a24`, `LEEME.md` sección 7): 141 de 147 secuencias coinciden base a base.
  - Difieren 6, todas de *Camelus*. Tres son modelos de *C. ferus* que RefSeq compensó por indels de su ensamblaje:
    se enmascaran los codones, y en *CCNB1* eso quita un residuo falso (A31).
  - Las otras tres vienen de dos exones restituidos en el proyecto previo. En *PLCZ1* de *C. ferus* y
    *C. dromedarius* faltaba un codón del genoma (Val360), que se instala; en *WBP2NL* de *C. ferus* se enmascara una
    base saltada.
- **Los otros 10 taxones de partida frente a su genoma** (`a31`, `LEEME.md` sección 15): 208 de 210 coinciden.
  *FBXO43* de *Capra* (modelo LOW QUALITY de RefSeq) se enmascara en columnas que el filtro ya excluía; *CDK1* de
  *Ovis* (cDNA antiguo) toma 2 bases sinónimas de su genoma.
- **Huecos** (`a25`, `LEEME.md` sección 8): el modelo de *WBP2NL* del yak leía a través de su parada propia; con
  313 aa entra en la matriz.
- ***ACTL9* en *Equus*** (`a27`, `a28`, `LEEME.md` secciones 10, 11 y 14): el gen no se perdió.
  - Está amplificado en tándem: el caballo tiene dos copias con ORF intacto de 416 aa (LOC100064420 y LOC111774307),
    y el burro seis. La copia del modelo anterior (LOC100064595) está degradada, con lesiones que comparten los
    équidos.
  - En RNA-seq de testículo de tres caballos se transcriben las tres copias. B1 (LOC100064420) se expresa en los tres
    y B2 en dos. La copia degradada también se transcribe, pero su ARN conserva los cambios de marco.
  - La matriz lleva B1 desde `a30c`, por decisión del usuario.
- ***ACTL9* en los rinocerontes** (`a29`, `a30`, `a30b`, `LEEME.md` secciones 12 y 13):
  - El rinoceronte blanco tiene unas 39 copias y ninguna intacta. La de la matriz tiene un cambio de marco real,
    confirmado en un segundo ensamblaje HiFi y compartido con el rinoceronte negro: es un pseudogén de los
    rinocerontes africanos.
  - Las proyecciones que TOGA da por intactas tienen cambios de marco que TOGA no cuenta (10 % inicial o pares que
    se compensan). Ninguna copia de los rinocerontes blanco, negro y de Sumatra tiene el marco completo; el tapir
    conserva una sola copia intacta.
  - No hay literatura sobre *ACTL9* en rinocerontes. Con ICSI, el esperma del rinoceronte blanco activa ovocitos sin
    ayuda, así que la pérdida está compensada de algún modo.
- **Sustituciones de linaje con los grupos externos** (`a26`, `LEEME.md` sección 9):
  - 73 de las 75 sustituciones de Camelidae de la matriz de 23 siguen siendo cambios en la troncal de los camélidos
    (PP ≥ 0.9). En 48, ningún otro de los 33 taxones tiene el residuo derivado; en 25 hay convergencia en algún grupo
    externo.
  - La reconstrucción ancestral da 111 cambios fijados y exclusivos en la troncal de Camelidae (43 radicales).
  - 82 de las 88 de Bovidae eran cambios de Pecora.
- **Árbol de especies** (`a11`-`a16`, `LEEME.md` secciones 5 y 5b): idéntico dentro de Cetartiodactyla con los cinco
  métodos; solo cambia la posición de *Myotis*. Alpaca + *Lama* refleja la introgresión de llama en la alpaca.
- **Selección** (294 análisis de codeml y 21 genes de RELAX; `LEEME.md` secciones 6-6d, 16 y 18):
  - Modelo de rama (troncales de Camelidae y Bovidae): ningún gen pasa q < 0.05.
  - Modelo C de clados frente a M2a_rel: *STIM1*, *CDC20*, *WEE2* y *ATP2A2* con q = 0.016.
  - RELAX (Camelidae frente a Bovidae): *WEE2* (k = 3.1, q = 0.0003) y *STIM1* (k = 0.45, q = 0.003).
  - Revisión de los sitios (`piloto_seleccion/resultados/sitios/`):
    - *STIM1*: los dos sitios que más pesan los comparten solo la alpaca y la llama; sin ellos, el LRT de CmC deja
      de ser significativo (p ≈ 0.07). Sin la alpaca, CmC sigue significativo (p = 0.015) y RELAX también (k = 0.50),
      pero el ω de los camélidos en la clase divergente baja de 1.16 a 0.65.
    - *WEE2*: señal difusa que viene de los bóvidos (cociente de aminoácido / sinónimas de 1.67 dentro de Bovidae,
      frente a 0.26 en camélidos). RELAX con Bovidae frente a los demás rumiantes da k = 0.46 (p = 0.014). aBSREL
      marca la troncal de Bovidae, pero el modelo A de rama-sitio de codeml no lo confirma (p = 0.22).
    - *CDC20*: señal difusa (74 sitios aportan más de 0.1); ω de la clase divergente ≈ 0.0001 en Bovidae.
    - *ATP2A2*: 7 taxones llevan SERCA2a (997 aa) y 25 SERCA2b (1042 aa). El codón 997 aporta 11.66 de un LRT de
      11.59; sin él, −0.17. Por decisión del usuario no se corrige ni se repite: queda como falso positivo.
  - Repetición tras las correcciones (`a32`): árboles, codeml y RELAX de *ACTL9*, *CCNB1*, *PLK1*, *PLCZ1*, *WBP2NL*
    y *CDK1*, más el concatenado y `a26`. El concatenado conserva la topología de T1 y las conclusiones no cambian.
- **Motivo PPxY de *WBP2NL*** (`a33`, `LEEME.md` sección 17): el PPxY de la primera repetición (PPGY 183 de *Bos*) es
  derivado de Cetruminantia. Los modelos del gato y del facóquero leen la repetición en otro marco (otro sitio de
  empalme), pero sus genomas codifican también el marco normal (2 y 5 PPxY); la región queda enmascarada en el
  filtrado.
- **PPxY de *WBP2*** (`a34`, `LEEME.md` sección 19): los 31 taxones con *WBP2* en RefSeq o en el genoma tienen sus
  tres PPxY (PPGY 167, PPPY 197 y PPPPPYY 249, en la isoforma de 261 aa), también los 7 camélidos. En el guanaco, la
  región del primer motivo tiene un indel de 1 nt y 5 diferencias en 30 nt donde llama y alpaca son idénticas:
  probable error de su ensamblaje. *Bison bonasus* no tiene *WBP2* anotado.

### Cómo comprobarlo

- **Entradas de la selección.** `piloto_seleccion/entradas/sha256.txt` tiene la huella de cada alineamiento y árbol
  usado:
  ```bash
  cd piloto_seleccion && sha256sum -c entradas/sha256.txt
  ```
- **Registro de ejecución.**
  - `piloto_seleccion/registro/codeml.tsv` y `relax.tsv`: inicio, fin, segundos y estado de cada análisis.
  - `registro/entorno.txt`: máquina, versiones y huella del binario de codeml, para cada fase (piloto, completa,
    a32).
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

### Programas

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

### Referencias de los métodos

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
- Wu et al. 2007, PAWP y su motivo PPxY: doi:10.1074/jbc.M609132200. Satouh et al. 2015, ratón sin *Wbp2nl*:
  doi:10.1095/biolreprod.115.131441. Hamilton et al. 2018, WBP2 en el espermatozoide de ratón:
  doi:10.1093/biolre/ioy156.
- Kirilenko et al. 2023, TOGA: doi:10.1126/science.abn3107. Hildebrandt et al. 2018, ICSI en rinoceronte blanco:
  doi:10.1038/s41467-018-04959-2.
