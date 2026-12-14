# Selección natural: codeml y RELAX (21 genes, 33 taxones)

Generado por `scripts/a18_resumir_piloto.py` a partir de las salidas de codeml y HyPhy. Diseño y abreviaturas en
`LEEME.md` (sección 7). Ejecución: `registro/` y `resultados/tiempos.csv`.

- codeml: **294 de 294** análisis terminados (réplicas en `resultados/codeml_replicas.csv`).
- RELAX: **21 de 21** genes terminados.
- *ATP2A2*: su CmC significativo es un artefacto de isoformas (último codón no homólogo; `LEEME.md`, sección 7).

## codeml

Mejor réplica de cada modelo. LRT con 2 g. l.; q de Benjamini-Hochberg sobre los genes con la prueba completa.

| Gen | ω M0 | ω fondo | ω troncal Camelidae | ω troncal Bovidae | p (q) ramas | ω2 CmC fondo / Camelidae / Bovidae | p (q) CmC | ω troncal Camelidae con T4 |
|---|---|---|---|---|---|---|---|---|
| ACTL7A | 0.141 | 0.14 | 0.22 | 0.0519 | 0.138 (0.406) | 0.572 / 0.696 / 0.261 | 0.234 (0.378) | 0.22 |
| ACTL9 | 0.119 | 0.119 | 0.117 | 0.152 | 0.973 (1) | 0.0171 / 0.0153 / 0.0001 | 0.151 (0.317) | 0.116 |
| ATP2A2 | 0.0334 | 0.034 | 0.0261 | 0.0001 | 0.594 (0.831) | 3.33 / 1.1 / 19.3 | 0.00305 (0.016) | 0.0262 |
| ATP2B1 | 0.0186 | 0.0178 | 0.0412 | 0.0001 | 0.13 (0.406) | 0.261 / 0.39 / 0.457 | 0.604 (0.668) | 0.0382 |
| CALM1 | 0.0001 | 0.0001 | 0.0001 | 0.0001 | 1 (1) | 0 / 0 / 0.0001 | 1 (1) | 0.0001 |
| CAMK2G | 0.0124 | 0.0123 | 0.0153 | 0.0001 | 0.916 (1) | 0 / 0.00555 / 0.0261 | 0.122 (0.317) | 0.0149 |
| CCNB1 | 0.147 | 0.147 | 0.167 | 0.0001 | 0.39 (0.629) | 0.287 / 0.638 / 0.766 | 0.172 (0.329) | 0.166 |
| CDC20 | 0.049 | 0.05 | 0.0366 | 0.0001 | 0.288 (0.549) | 0.162 / 0.174 / 0.0001 | 0.00188 (0.016) | 0.0389 |
| CDK1 | 0.028 | 0.0272 | 0.0279 | 0.352 | 0.276 (0.549) | 0.379 / 0 / 0.0001 | 0.405 (0.5) | 0.0278 |
| FBXO43 | 0.365 | 0.366 | 0.346 | 0.523 | 0.916 (1) | 0.345 / 0.418 / 0.202 | 0.311 (0.436) | 0.347 |
| ITPR1 | 0.0117 | 0.012 | 0.00423 | 0.0181 | 0.0251 (0.264) | 0.193 / 0.0615 / 0.109 | 0.0266 (0.0797) | 0.00425 |
| ITPR2 | 0.0341 | 0.0348 | 0.0226 | 0.0383 | 0.145 (0.406) | 0.234 / 0.226 / 0.171 | 0.735 (0.772) | 0.0233 |
| ITPR3 | 0.0187 | 0.0189 | 0.0111 | 0.0412 | 0.0611 (0.406) | 0.179 / 0.0898 / 0.116 | 0.0186 (0.0783) | 0.0107 |
| MARCKS | 0.169 | 0.167 | 0.169 | 999 | 0.0991 (0.406) | 0.0235 / 0.00899 / 0.085 | 0.504 (0.588) | 0.168 |
| ORAI1 | 0.0396 | 0.0394 | 0.0439 | 0.0001 | 0.971 (1) | 0.175 / 0.282 / 0.289 | 0.349 (0.459) | 0.0445 |
| PLCZ1 | 0.357 | 0.362 | 0.264 | 1.06 | 0.241 (0.549) | 3.06 / 2 / 1.44 | 0.151 (0.317) | 0.266 |
| PLK1 | 0.0358 | 0.0356 | 0.0284 | 0.0891 | 0.447 (0.671) | 0.211 / 0.15 / 0.365 | 0.301 (0.436) | 0.0285 |
| STIM1 | 0.0612 | 0.0601 | 0.112 | 0.0001 | 0.155 (0.406) | 0.364 / 1.16 / 0.0376 | 0.00276 (0.016) | 0.112 |
| STIMATE | 0.0609 | 0.0609 | 0.0605 | 0.0001 | 1 (1) | 0.409 / 0.124 / 0.0001 | 0.191 (0.335) | 0.0662 |
| WBP2NL | 0.598 | 0.589 | 0.909 | 0.356 | 0.365 (0.629) | 4.04 / 2.89 / 0.358 | 0.0251 (0.0797) | 0.909 |
| WEE2 | 0.382 | 0.385 | 0.261 | 999 | 0.00956 (0.201) | 0.293 / 0.0681 / 0.458 | 0.000798 (0.016) | 0.259 |

**Convergencia.** Réplicas que alcanzan la mejor lnL de su modelo (a 0.01 o menos): ACTL7A CmC 1/5; ACTL7A M2a_rel 5/5; ACTL7A ramas_T1 2/2; ACTL9 CmC 1/5; ACTL9 M2a_rel 4/5; ACTL9 ramas_T1 2/2; ATP2A2 CmC 3/5; ATP2A2 M2a_rel 2/5; ATP2A2 ramas_T1 2/2; ATP2B1 CmC 3/5; ATP2B1 M2a_rel 3/5; ATP2B1 ramas_T1 2/2; CALM1 CmC 5/5; CALM1 M2a_rel 5/5; CALM1 ramas_T1 2/2; CAMK2G CmC 2/5; CAMK2G M2a_rel 3/5; CAMK2G ramas_T1 2/2; CCNB1 CmC 2/5; CCNB1 M2a_rel 4/5; CCNB1 ramas_T1 2/2; CDC20 CmC 3/5; CDC20 M2a_rel 4/5; CDC20 ramas_T1 2/2; CDK1 CmC 4/5; CDK1 M2a_rel 4/5; CDK1 ramas_T1 2/2; FBXO43 CmC 3/5; FBXO43 M2a_rel 4/5; FBXO43 ramas_T1 2/2; ITPR1 CmC 2/5; ITPR1 M2a_rel 4/5; ITPR1 ramas_T1 2/2; ITPR2 CmC 4/5; ITPR2 M2a_rel 3/5; ITPR2 ramas_T1 2/2; ITPR3 CmC 1/5; ITPR3 M2a_rel 3/5; ITPR3 ramas_T1 2/2; MARCKS CmC 1/5; MARCKS M2a_rel 5/5; MARCKS ramas_T1 2/2; ORAI1 CmC 2/5; ORAI1 M2a_rel 4/5; ORAI1 ramas_T1 2/2; PLCZ1 CmC 3/5; PLCZ1 M2a_rel 2/5; PLCZ1 ramas_T1 2/2; PLK1 CmC 2/5; PLK1 M2a_rel 4/5; PLK1 ramas_T1 2/2; STIM1 CmC 4/5; STIM1 M2a_rel 5/5; STIM1 ramas_T1 2/2; STIMATE CmC 4/5; STIMATE M2a_rel 4/5; STIMATE ramas_T1 2/2; WBP2NL CmC 5/5; WBP2NL M2a_rel 4/5; WBP2NL ramas_T1 2/2; WEE2 CmC 3/5; WEE2 M2a_rel 3/5; WEE2 ramas_T1 2/2.

Modelos cuyo mejor valor lo encontró una sola réplica: 4 (ACTL7A CmC, ACTL9 CmC, ITPR3 CmC, MARCKS CmC). Si es CmC, su LRT frente a M2a_rel puede estar subestimado (la prueba es conservadora); si es M2a_rel, sobrestimado.

## RELAX (prueba: Camelidae; referencia: Bovidae)

k < 1: relajación en Camelidae respecto de Bovidae; k > 1: intensificación.

| Gen | k | LRT | p | q (BH) |
|---|---|---|---|---|
| ACTL7A | 0.725 | 2.8 | 0.0945 | 0.284 |
| ACTL9 | 0.863 | 0.634 | 0.426 | 0.678 |
| ATP2A2 | 1.2 | 2.13 | 0.144 | 0.337 |
| ATP2B1 | 1.01 | 0.00437 | 0.947 | 1 |
| CALM1 | 1.36 | -1.38e-07 | 1 | 1 |
| CAMK2G | 0.793 | 0.919 | 0.338 | 0.591 |
| CCNB1 | 1.14 | 0.175 | 0.676 | 0.887 |
| CDC20 | 0.261 | 4.17 | 0.0411 | 0.216 |
| CDK1 | 0.98 | 0.000843 | 0.977 | 1 |
| FBXO43 | 0.835 | 0.252 | 0.616 | 0.862 |
| ITPR1 | 1.38 | 5.65 | 0.0175 | 0.122 |
| ITPR2 | 1.06 | 0.565 | 0.452 | 0.678 |
| ITPR3 | 1.09 | 1.48 | 0.224 | 0.428 |
| MARCKS | 1 | 0.000194 | 0.989 | 1 |
| ORAI1 | 1.57 | 1.5 | 0.221 | 0.428 |
| PLCZ1 | 1.46 | 2.49 | 0.114 | 0.3 |
| PLK1 | 1.34 | 3.24 | 0.0717 | 0.267 |
| STIM1 | 0.452 | 13.3 | 0.000262 | 0.00275 |
| STIMATE | 1.01 | 0.00067 | 0.979 | 1 |
| WBP2NL | 0.26 | 3.14 | 0.0763 | 0.267 |
| WEE2 | 3.12 | 18.7 | 1.51e-05 | 0.000316 |

Corrida completa: los q de BH se calculan sobre los 21 genes.
