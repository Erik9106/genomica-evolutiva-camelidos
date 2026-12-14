# Sitios que sostienen las señales de *CDC20* y *ATP2A2*

Generado por `scripts/a20_sitios.py`. Contribución por sitio al LRT del modelo C de clados (CmC frente a M2a_rel, mejor réplica de cada uno) y evidence ratio por sitio de RELAX (2 ln ER). Posición = codón del alineamiento filtrado (`piloto_seleccion/entradas/<GEN>.phy`), contado desde 1. Grupos: Cam = Camelidae (7), Bov = Bovidae (8), Resto = los demás taxones. En cada columna, residuo y número de taxones (N5S2: 5 con N y 2 con S).

Abreviaturas: Cfer, Cbac y Cdro = *Camelus ferus*, *C. bactrianus* y *C. dromedarius*; Vpac y Vvic = *Vicugna pacos* y *V. vicugna*; Lgua y Lgla = *Lama guanicoe* y *L. glama*; Btau, Bind y Bgru = *Bos taurus*, *B. indicus* y *B. grunniens*; Bbis y Bbon = *Bison bison* y *B. bonasus*; Bbub = *Bubalus bubalis*; Chir = *Capra hircus*; Oari = *Ovis aries*.

## *CDC20* (499 codones)

- **codeml.** LRT CmC frente a M2a_rel = 12.56 (CmC: `CmC_r0`, lnL -6110.469; M2a_rel: `M2a_rel_r0`, lnL -6116.746). Sitios con aporte > 0.1: 74. Los 15 primeros suman 6.73; el primero, 0.76; los 5 primeros, 2.82. Los sitios con aporte negativo restan 9.44.
- **RELAX.** k = 0.261, LRT = 4.17. Sitios con 2 ln ER > 0.1: 4; los 15 primeros suman 19.65 de 19.73.
- **Coinciden** 4 de los 15 sitios principales de cada prueba.
- **Cambios de aminoácido exclusivos** (residuo que solo tiene el grupo): Camelidae 1 sitios, Bovidae 1. **Sitios variables dentro del grupo:** Camelidae 2, Bovidae 1.
- **Entrada de codeml frente a la matriz actual:** idénticas.
- **Correcciones desde el genoma en este gen:** Sus_scrofa (sin2 sin166 sin499); Phacochoerus_africanus (79 80 81).

### Los 15 sitios que más aportan al LRT de CmC

| Pos | Aporte | NEB clase 2 | RELAX 2 ln ER | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |
|---|---|---|---|---|---|---|---|---|
| 487 | 0.76 | 0.98 | 7.97 | N6S1 | Lgua | S8 | S18 |  |
| 395 | 0.55 | 0.99 | -0.03 | A7 |  | A8 | A17S1 |  |
| 322 | 0.52 | 0.24 | -0.01 | R7 |  | R8 | R18 |  |
| 103 | 0.50 | 0.87 | -0.04 | N7 |  | N8 | N12D5E1 |  |
| 210 | 0.49 | 0.98 | -0.04 | S7 |  | S8 | S15N3 |  |
| 332 | 0.47 | 0.92 | -0.02 | L7 |  | L8 | L17I1 |  |
| 281 | 0.45 | 0.19 | -0.02 | L7 |  | L8 | L18 |  |
| 468 | 0.45 | 0.16 | -0.03 | R7 |  | R8 | R18 |  |
| 233 | 0.41 | 0.99 | 3.90 | S7 |  | A8 | A17S1 |  |
| 409 | 0.40 | 0.99 | 3.90 | S7 |  | P8 | P17S1 |  |
| 343 | 0.37 | 0.40 | -0.03 | G7 |  | G8 | G14S3A1 |  |
| 39 | 0.37 | 0.99 | 3.96 | V4A3 | Cfer,Cbac,Cdro | A8 | A17V1 |  |
| 102 | 0.36 | 0.97 | -0.02 | E7 |  | D8 | E12D6 |  |
| 477 | 0.34 | 0.99 | -0.02 | P7 |  | P8 | P16A2 |  |
| 36 | 0.30 | 0.85 | -0.03 | A7 |  | A8 | A15T2S1 |  |

### Los 15 sitios con mayor evidence ratio de RELAX

| Pos | RELAX 2 ln ER | Aporte CmC | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |
|---|---|---|---|---|---|---|---|
| 487 | 7.97 | 0.76 | N6S1 | Lgua | S8 | S18 |  |
| 39 | 3.96 | 0.37 | V4A3 | Cfer,Cbac,Cdro | A8 | A17V1 |  |
| 409 | 3.90 | 0.40 | S7 |  | P8 | P17S1 |  |
| 233 | 3.90 | 0.41 | S7 |  | A8 | A17S1 |  |
| 270 | -0.01 | -0.00 | R7 |  | R8 | R18 |  |
| 262 | -0.01 | -0.02 | R7 |  | R8 | R18 |  |
| 120 | -0.01 | -0.00 | L7 |  | L8 | L18 |  |
| 348 | -0.01 | -0.00 | L7 |  | L8 | L18 |  |
| 371 | -0.01 | -0.00 | L7 |  | L8 | L18 |  |
| 141 | -0.01 | -0.00 | P7 |  | P8 | P18 |  |
| 225 | -0.01 | -0.00 | P7 |  | P8 | P18 |  |
| 16 | -0.01 | -0.01 | L7 |  | L8 | L18 |  |
| 187 | -0.01 | -0.02 | L7 |  | L8 | L18 |  |
| 58 | -0.01 | -0.04 | R7 |  | R8 | R18 |  |
| 171 | -0.01 | -0.02 | L7 |  | L8 | L18 |  |

### Controles

- **LRT de CmC sin los dos sitios que más aportan** (487 y 395; resta directa, sin reoptimizar): 11.25, p ≈ 0.00361 (2 g. l.).
- **Cambios exclusivos de una sola especie** (aminoácido / sinónimos): Bos_taurus 0/0, Capra_hircus 0/0, Ovis_aries 1/1, Camelus_ferus 0/0, Camelus_bactrianus 0/0, Camelus_dromedarius 0/1, Vicugna_pacos 0/0, Vicugna_vicugna 0/0, Lama_guanicoe 0/0, Lama_glama 0/0, Bos_indicus 0/0, Bos_grunniens 0/1, Bubalus_bubalis 0/3, Bison_bison 0/0, Bison_bonasus 0/0. Máximo fuera de los dos grupos: 21 (Myotis_myotis).
- **Diferencias por par dentro del grupo** (aminoácido, sinónimas, cociente): Camelidae 0.9, 4.0, 0.21; Bovidae 0.2, 14.7, 0.02.
- **Linaje de los cambios de aminoácido dentro de cada grupo** (especies con el residuo derivado; número de sitios):
  - Camelidae: Lgla+Lgua+Vpac+Vvic 1; Cbac+Cdro+Cfer+Lgla+Vpac+Vvic 1.
  - Bovidae: Oari 1.

## *ATP2A2* (997 codones)

- **codeml.** LRT CmC frente a M2a_rel = 11.59 (CmC: `CmC_r1`, lnL -11723.729; M2a_rel: `M2a_rel_r4`, lnL -11729.523). Sitios con aporte > 0.1: 1. Los 15 primeros suman 12.61; el primero, 11.66; los 5 primeros, 11.99. Los sitios con aporte negativo restan 9.03.
- **RELAX.** k = 1.203, LRT = 2.13. Sitios con 2 ln ER > 0.1: 0; los 15 primeros suman 1.07 de 16.93.
- **Coinciden** 3 de los 15 sitios principales de cada prueba.
- **Cambios de aminoácido exclusivos** (residuo que solo tiene el grupo): Camelidae 3 sitios, Bovidae 6. **Sitios variables dentro del grupo:** Camelidae 4, Bovidae 13.
- **Entrada de codeml frente a la matriz actual:** Camelus_ferus, codones 630 631 632 742 743 744 distintos (corrección posterior a la corrida).
- **Correcciones desde el genoma en este gen:** Sus_scrofa (sin862); Equus_caballus (sin811); Canis_lupus_familiaris (sin631); Felis_catus (sin432 K435E sin436 F437V sin640 sin713 sin746 sin897).

### Los 15 sitios que más aportan al LRT de CmC

| Pos | Aporte | NEB clase 2 | RELAX 2 ln ER | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |
|---|---|---|---|---|---|---|---|---|
| 997 | 11.66 | 1.00 | 0.02 | P7 |  | P6E2 | P13E5 |  |
| 852 | 0.10 | 0.00 | 0.07 | A7 |  | A8 | A18 |  |
| 555 | 0.09 | 0.00 | 0.08 | S7 |  | S8 | S18 |  |
| 945 | 0.08 | 0.00 | 0.04 | L7 |  | L8 | L18 |  |
| 641 | 0.07 | 0.00 | 0.06 | F7 |  | F8 | F18 |  |
| 280 | 0.07 | 0.00 | 0.07 | N7 |  | N8 | N18 |  |
| 299 | 0.07 | 0.00 | 0.06 | A7 |  | A8 | A18 |  |
| 880 | 0.06 | 0.00 | 0.06 | P7 |  | P8 | P18 |  |
| 799 | 0.06 | 0.00 | 0.04 | D7 |  | D8 | D18 |  |
| 389 | 0.06 | 0.00 | 0.05 | Y7 |  | Y8 | Y18 |  |
| 715 | 0.06 | 0.00 | 0.06 | I7 |  | I8 | I18 |  |
| 728 | 0.06 | 0.00 | 0.06 | T7 |  | T8 | T18 |  |
| 859 | 0.06 | 0.00 | 0.03 | D7 |  | E8 | D10E8 |  |
| 507 | 0.06 | 0.00 | 0.05 | S7 |  | S8 | S18 |  |
| 751 | 0.06 | 0.00 | 0.06 | A7 |  | A8 | A18 |  |

### Los 15 sitios con mayor evidence ratio de RELAX

| Pos | RELAX 2 ln ER | Aporte CmC | Cam | Camélidos con el residuo minoritario | Bov | Resto | Marcas |
|---|---|---|---|---|---|---|---|
| 996 | 0.09 | -0.14 | M7 |  | M6L2 | M13L5 |  |
| 752 | 0.08 | 0.03 | I7 |  | I8 | I18 |  |
| 555 | 0.08 | 0.09 | S7 |  | S8 | S18 |  |
| 847 | 0.07 | -0.01 | T7 |  | T8 | T18 |  |
| 630 | 0.07 | -0.01 | T7 |  | T8 | T18 |  |
| 767 | 0.07 | -0.04 | N7 |  | N8 | N18 |  |
| 624 | 0.07 | -0.01 | T7 |  | T8 | T18 |  |
| 929 | 0.07 | -0.01 | N7 |  | N8 | N18 |  |
| 625 | 0.07 | -0.15 | G7 |  | G8 | G18 |  |
| 403 | 0.07 | 0.03 | K7 |  | K8 | K14N3Q1 |  |
| 280 | 0.07 | 0.07 | N7 |  | N8 | N18 |  |
| 742 | 0.07 | 0.01 | I7 |  | I8 | I18 |  |
| 852 | 0.07 | 0.10 | A7 |  | A8 | A18 |  |
| 980 | 0.07 | 0.02 | D7 |  | D8 | D18 |  |
| 457 | 0.07 | -0.07 | T7 |  | T8 | T18 |  |

### Controles

- **LRT de CmC sin los dos sitios que más aportan** (997 y 852; resta directa, sin reoptimizar): -0.17, p ≈ 1 (2 g. l.).
- **Cambios exclusivos de una sola especie** (aminoácido / sinónimos): Bos_taurus 0/0, Capra_hircus 2/5, Ovis_aries 0/1, Camelus_ferus 1/0, Camelus_bactrianus 0/0, Camelus_dromedarius 0/0, Vicugna_pacos 0/0, Vicugna_vicugna 0/0, Lama_guanicoe 0/0, Lama_glama 0/0, Bos_indicus 0/0, Bos_grunniens 1/1, Bubalus_bubalis 2/7, Bison_bison 0/1, Bison_bonasus 0/0. Máximo fuera de los dos grupos: 19 (Myotis_myotis).
- **Diferencias por par dentro del grupo** (aminoácido, sinónimas, cociente): Camelidae 2.0, 17.5, 0.11; Bovidae 5.0, 38.8, 0.13.
- **Linaje de los cambios de aminoácido dentro de cada grupo** (especies con el residuo derivado; número de sitios):
  - Camelidae: Cbac+Cdro+Cfer 2; Cfer 1; Lgla+Lgua+Vpac+Vvic 1.
  - Bovidae: Bind+Bbub 3; Bbub 2; Chir 2; Bbub+Chir 2; Bbis+Bbon+Bgru+Bind+Btau+Bbub 1; Bbis+Bbon+Bind+Btau 1; Bgru 1; Bind+Btau+Chir+Oari 1.
