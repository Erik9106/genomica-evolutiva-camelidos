# Sitios que sostienen las señales de *STIM1* y *WEE2*

Generado por `scripts/a20_sitios.py`. Contribución por sitio al LRT del modelo C de clados (CmC frente a M2a_rel, mejor réplica de cada uno) y evidence ratio por sitio de RELAX (2 ln ER). Posición = codón del alineamiento filtrado (`piloto_seleccion/entradas/<GEN>.phy`), contado desde 1. Grupos: Cam = Camelidae (7), Bov = Bovidae (8), Resto = los demás taxones. En cada columna, residuo y número de taxones (N5S2: 5 con N y 2 con S).

Abreviaturas: Cfer, Cbac y Cdro = *Camelus ferus*, *C. bactrianus* y *C. dromedarius*; Vpac y Vvic = *Vicugna pacos* y *V. vicugna*; Lgua y Lgla = *Lama guanicoe* y *L. glama*; Btau, Bind y Bgru = *Bos taurus*, *B. indicus* y *B. grunniens*; Bbis y Bbon = *Bison bison* y *B. bonasus*; Bbub = *Bubalus bubalis*; Chir = *Capra hircus*; Oari = *Ovis aries*.

## *STIM1* (683 codones)

- **codeml.** LRT CmC frente a M2a_rel = 11.79 (CmC: `CmC_r0`, lnL -7937.051; M2a_rel: `M2a_rel_r0`, lnL -7942.944). Sitios con aporte > 0.1: 61. Los 15 primeros suman 19.13; el primero, 3.52; los 5 primeros, 11.41. Los sitios con aporte negativo restan 20.90.
- **RELAX.** k = 0.452, LRT = 13.32. Sitios con 2 ln ER > 0.1: 15; los 15 primeros suman 65.73 de 65.73.
- **Coinciden** 12 de los 15 sitios principales de cada prueba.
- **Cambios de aminoácido exclusivos** (residuo que solo tiene el grupo): Camelidae 9 sitios, Bovidae 3. **Sitios variables dentro del grupo:** Camelidae 6, Bovidae 4.
- **Entrada de codeml frente a la matriz actual:** idénticas.
- **Correcciones desde el genoma en este gen:** Sus_scrofa (sin72 sin81 sin387 P400S sin452 sin662).

### Los 15 sitios que más aportan al LRT de CmC

| Pos | Aporte | NEB clase 2 | RELAX 2 ln ER | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |
|---|---|---|---|---|---|---|---|---|
| 441 | 3.52 | 0.98 | 7.72 | N5S2 | Vpac,Lgla | N8 | N18 |  |
| 604 | 3.06 | 0.93 | 7.69 | S5T2 | Vpac,Lgla | S8 | S10G8 |  |
| 28 | 1.72 | 0.91 | 3.84 | S4G3 | Cfer,Cbac,Cdro | S8 | S16G1N1 |  |
| 533 | 1.61 | 0.93 | 3.86 | S4P3 | Cfer,Cbac,Cdro | P8 | P15L3 |  |
| 7 | 1.50 | 0.88 | 3.85 | F4L3 | Cfer,Cbac,Cdro | L8 | L15V3 |  |
| 525 | 1.40 | 0.95 | 3.76 | T7 |  | M8 | M16T2 |  |
| 558 | 1.39 | 0.92 | 3.85 | M7 |  | I8 | I16M2 |  |
| 52 | 0.89 | 0.69 | 3.90 | L7 |  | P8 | P18 |  |
| 529 | 0.79 | 0.63 | 3.89 | L7 |  | Q8 | Q18 |  |
| 542 | 0.77 | 0.80 | 3.86 | V4A3 | Cfer,Cbac,Cdro | A8 | A17V1 |  |
| 600 | 0.76 | 0.68 | 3.92 | L7 |  | P8 | S9P9 |  |
| 101 | 0.56 | 0.54 | 3.90 | A7 |  | V8 | V18 |  |
| 165 | 0.40 | 0.04 | -0.11 | L7 |  | L8 | L18 |  |
| 141 | 0.39 | 0.04 | -0.09 | T7 |  | T8 | T18 |  |
| 552 | 0.37 | 0.02 | -0.17 | N7 |  | N8 | N18 |  |

### Los 15 sitios con mayor evidence ratio de RELAX

| Pos | RELAX 2 ln ER | Aporte CmC | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |
|---|---|---|---|---|---|---|---|
| 441 | 7.72 | 3.52 | N5S2 | Vpac,Lgla | N8 | N18 |  |
| 604 | 7.69 | 3.06 | S5T2 | Vpac,Lgla | S8 | S10G8 |  |
| 600 | 3.92 | 0.76 | L7 |  | P8 | S9P9 |  |
| 43 | 3.91 | 0.05 | E7 |  | A8 | A13V4E1 |  |
| 23 | 3.91 | -1.33 | F7 |  | L7F1 | L17F1 |  |
| 101 | 3.90 | 0.56 | A7 |  | V8 | V18 |  |
| 52 | 3.90 | 0.89 | L7 |  | P8 | P18 |  |
| 529 | 3.89 | 0.79 | L7 |  | Q8 | Q18 |  |
| 608 | 3.88 | -0.54 | T7 |  | H8 | H9L5P4 |  |
| 542 | 3.86 | 0.77 | V4A3 | Cfer,Cbac,Cdro | A8 | A17V1 |  |
| 533 | 3.86 | 1.61 | S4P3 | Cfer,Cbac,Cdro | P8 | P15L3 |  |
| 7 | 3.85 | 1.50 | F4L3 | Cfer,Cbac,Cdro | L8 | L15V3 |  |
| 558 | 3.85 | 1.39 | M7 |  | I8 | I16M2 |  |
| 28 | 3.84 | 1.72 | S4G3 | Cfer,Cbac,Cdro | S8 | S16G1N1 |  |
| 525 | 3.76 | 1.40 | T7 |  | M8 | M16T2 |  |

### Controles

- **LRT de CmC sin los dos sitios que más aportan** (441 y 604; resta directa, sin reoptimizar): 5.21, p ≈ 0.0738 (2 g. l.).
- **Cambios exclusivos de una sola especie** (aminoácido / sinónimos): Bos_taurus 0/0, Capra_hircus 0/4, Ovis_aries 1/1, Camelus_ferus 0/0, Camelus_bactrianus 0/0, Camelus_dromedarius 0/0, Vicugna_pacos 0/0, Vicugna_vicugna 0/0, Lama_guanicoe 0/1, Lama_glama 0/0, Bos_indicus 0/0, Bos_grunniens 0/1, Bubalus_bubalis 0/3, Bison_bison 1/2, Bison_bonasus 0/0. Máximo fuera de los dos grupos: 16 (Myotis_myotis).
- **Diferencias por par dentro del grupo** (aminoácido, sinónimas, cociente): Camelidae 3.2, 8.2, 0.40; Bovidae 1.2, 19.7, 0.06.
- **Linaje de los cambios de aminoácido dentro de cada grupo** (especies con el residuo derivado; número de sitios):
  - Camelidae: Lgla+Lgua+Vpac+Vvic 3; Lgla+Vpac 2; Cbac+Cdro+Cfer 1.
  - Bovidae: Oari 2; Chir+Oari 1; Bbis 1.

## *WEE2* (564 codones)

- **codeml.** LRT CmC frente a M2a_rel = 14.27 (CmC: `CmC_r0`, lnL -11598.787; M2a_rel: `M2a_rel_r0`, lnL -11605.920). Sitios con aporte > 0.1: 116. Los 15 primeros suman 12.09; el primero, 1.43; los 5 primeros, 5.26. Los sitios con aporte negativo restan 36.40.
- **RELAX.** k = 3.119, LRT = 18.73. Sitios con 2 ln ER > 0.1: 511; los 15 primeros suman 11.85 de 137.64.
- **Coinciden** 0 de los 15 sitios principales de cada prueba.
- **Cambios de aminoácido exclusivos** (residuo que solo tiene el grupo): Camelidae 13 sitios, Bovidae 45. **Sitios variables dentro del grupo:** Camelidae 9, Bovidae 65.
- **Entrada de codeml frente a la matriz actual:** idénticas.
- **Correcciones desde el genoma en este gen:** Sus_scrofa (sin118).

### Los 15 sitios que más aportan al LRT de CmC

| Pos | Aporte | NEB clase 2 | RELAX 2 ln ER | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |
|---|---|---|---|---|---|---|---|---|
| 432 | 1.43 | 0.97 | 0.27 | E7 |  | E6Q1G1 | E18 | tramo de marco Mus_musculus |
| 362 | 1.36 | 0.92 | 0.33 | E7 |  | E6D1Q1 | E17D1 | tramo de marco Mus_musculus |
| 353 | 0.91 | 0.82 | 0.30 | Q7 |  | Q6E2 | Q17P1 | tramo de marco Mus_musculus |
| 61 | 0.81 | 0.00 | -4.79 | G4S3 | Cfer,Cbac,Cdro | L8 | L15-2S1 | tramo aberrante Mus_musculus; tramo de marco Mus_musculus; 2 huecos o ambiguos en la columna |
| 540 | 0.76 | 0.67 | 0.21 | S7 |  | L5S3 | S17P1 | tramo aberrante Mus_musculus; tramo de marco Mus_musculus; 6 huecos en ±5 codones |
| 466 | 0.75 | 0.90 | 0.38 | N7 |  | S6N2 | N12S4D2 | tramo de marco Mus_musculus |
| 512 | 0.74 | 0.94 | 0.18 | E7 |  | Q6E2 | E17K1 | tramo de marco Mus_musculus |
| 310 | 0.74 | 0.95 | 0.20 | N7 |  | S5N3 | N17D1 | tramo de marco Mus_musculus |
| 374 | 0.70 | 0.86 | 0.26 | N7 |  | D7E1 | N13D4S1 | tramo de marco Mus_musculus |
| 7 | 0.69 | 0.84 | 0.35 | N7 |  | N6H2 | N12D5-1 | 1 huecos o ambiguos en la columna |
| 255 | 0.69 | 0.90 | 0.29 | N7 |  | T8 | N16-1S1 | tramo de marco Mus_musculus; 1 huecos o ambiguos en la columna |
| 279 | 0.66 | 0.74 | 0.39 | A7 |  | A8 | A14S4 | tramo de marco Mus_musculus |
| 69 | 0.64 | 0.85 | 0.34 | T7 |  | A7T1 | T14A3-1 | tramo de marco Mus_musculus; tramo de marco Myotis_myotis; 1 huecos o ambiguos en la columna |
| 545 | 0.62 | 0.87 | 0.43 | R7 |  | C5R3 | R17-1 | tramo aberrante Mus_musculus; tramo de marco Mus_musculus; 1 huecos o ambiguos en la columna |
| 343 | 0.62 | 0.31 | 0.35 | P7 |  | P8 | P18 | tramo de marco Mus_musculus |

### Los 15 sitios con mayor evidence ratio de RELAX

| Pos | RELAX 2 ln ER | Aporte CmC | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |
|---|---|---|---|---|---|---|---|
| 25 | 0.89 | -0.34 | N7 |  | N8 | N8S2D2-2I1K1H1A1 | 2 huecos o ambiguos en la columna |
| 527 | 0.89 | -0.33 | G7 |  | G7S1 | G9C4H2E2A1 | tramo aberrante Mus_musculus; tramo de marco Mus_musculus |
| 143 | 0.85 | 0.04 | T7 |  | I8 | T9I4K2V2M1 | tramo de marco Mus_musculus |
| 64 | 0.84 | -0.10 | V7 |  | E8 | V9-3E2I2T1A1 | tramo de marco Mus_musculus; 3 huecos o ambiguos en la columna |
| 106 | 0.84 | -0.13 | C7 |  | C8 | C15S1P1-1 | tramo aberrante Mus_musculus; tramo de marco Manis_javanica; tramo de marco Mus_musculus; 1 huecos o ambiguos en la columna |
| 4 | 0.84 | -0.19 | N7 |  | H5N3 | N10S4K1T1-1G1 | 1 huecos o ambiguos en la columna |
| 439 | 0.78 | -0.36 | A7 |  | T7A1 | A12T5D1 | tramo de marco Mus_musculus |
| 559 | 0.77 | -0.46 | W7 |  | S6L2 | W5C5S3R2-1L1Y1 | 1 huecos o ambiguos en la columna |
| 140 | 0.76 | -0.14 | G7 |  | G8 | G9V3A2S2L1I1 | tramo de marco Mus_musculus |
| 68 | 0.76 | -0.18 | N7 |  | S8 | S5H4N4D2-2G1 | tramo de marco Mus_musculus; tramo de marco Myotis_myotis; 2 huecos o ambiguos en la columna |
| 542 | 0.76 | -0.30 | S7 |  | N5S3 | S16H1C1 | tramo aberrante Mus_musculus; tramo de marco Mus_musculus; 4 huecos en ±5 codones |
| 433 | 0.72 | 0.18 | S7 |  | L6S2 | S15A3 | tramo de marco Mus_musculus |
| 315 | 0.72 | 0.10 | P7 |  | P8 | P13C3L2 | tramo de marco Mus_musculus |
| 47 | 0.71 | -0.13 | V7 |  | G8 | V6A3G3S2H2-1P1 | tramo aberrante Mus_musculus; tramo de marco Mus_musculus; 1 huecos o ambiguos en la columna |
| 104 | 0.71 | -0.15 | P7 |  | S8 | P9L3S3-1V1I1 | tramo aberrante Mus_musculus; tramo de marco Manis_javanica; tramo de marco Mus_musculus; 1 huecos o ambiguos en la columna |

### Controles

- **LRT de CmC sin los dos sitios que más aportan** (432 y 362; resta directa, sin reoptimizar): 11.48, p ≈ 0.00321 (2 g. l.).
- **Cambios exclusivos de una sola especie** (aminoácido / sinónimos): Bos_taurus 0/2, Capra_hircus 2/4, Ovis_aries 5/2, Camelus_ferus 0/0, Camelus_bactrianus 0/0, Camelus_dromedarius 2/0, Vicugna_pacos 0/0, Vicugna_vicugna 0/0, Lama_guanicoe 0/2, Lama_glama 0/0, Bos_indicus 2/0, Bos_grunniens 1/0, Bubalus_bubalis 9/5, Bison_bison 0/0, Bison_bonasus 0/0. Máximo fuera de los dos grupos: 104 (Mus_musculus).
- **Diferencias por par dentro del grupo** (aminoácido, sinónimas, cociente): Camelidae 4.1, 16.0, 0.26; Bovidae 26.2, 15.7, 1.67.
- **Linaje de los cambios de aminoácido dentro de cada grupo** (especies con el residuo derivado; número de sitios):
  - Camelidae: Cbac+Cdro 2; Cbac+Cdro+Cfer 2; Cdro 2; Lgla+Lgua+Vpac+Vvic 1; (sin grupo externo que decida) 1; Lgua 1.
  - Bovidae: Bbis+Bbon+Bgru+Bind+Btau 14; Chir+Oari 13; Bbub 9; Bbis+Bbon+Bgru+Bind+Btau+Bbub 7; Oari 4; Chir 3; Bbub+Oari 2; (sin grupo externo que decida) 2.
