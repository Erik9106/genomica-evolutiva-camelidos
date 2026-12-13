# Piloto de selección: codeml y RELAX sobre la matriz de 33 taxones

Generado por `scripts/a18_resumir_piloto.py` a partir de `piloto_seleccion/registro/` y de las salidas de codeml
y HyPhy. Diseño, árboles y ajustes en `scripts/a17_preparar_seleccion.py`; ejecución en `scripts/a17_piloto_wsl.sh`.

## Ejecución

```
inicio: 2026-12-12 23:33:44 -05   limite: 2026-12-13 06:33:44 -05  (7 h)
colas: codeml 14 procesos de 1 hilo; RELAX 2 trabajos de 5 hilos
sistema: Linux 6.18.58.1-microsoft-standard-WSL2 x86_64; 24 nucleos; 15 GB de RAM
cpu: AMD Ryzen 9 9900X 12-Core Processor
codeml: /mnt/c/Users/ErikJ/Proyecto_ejecutar/bioinformatica_OE1/herramientas/paml-4.10.10-linux-x86_64/bin/codeml (PAML 4.10.10; sha256 5e43b591910b5627)
hyphy: HYPHY 2.5.103(MP) for Linux on x86_64 x86 SSE4 SIMD zlib (v1.3.2)
fin: 2026-12-13 06:33:44 -05 (420 min)
```

- codeml: **168 de 168** análisis terminados (estados en `resultados/codeml_replicas.csv`).
- RELAX: **10 de 21** genes terminados.

### Tiempo frente al OE1 (14 taxones, mismo análisis y gen)

| Análisis | Genes | Factor mediano | Intervalo |
|---|---|---|---|
| M0 (OE1: M0) | 21 | 14.4 | 10.0-24.0 |
| ramas_T1 (OE1: dosratios) | 21 | 13.5 | 8.6-19.8 |
| CmC (OE1: M2a) | 21 | 14.6 | 8.8-28.7 |
| M2a_rel (OE1: M2a) | 21 | 12.2 | 5.7-24.0 |

CmC se compara con M2a del OE1 (no se corrió CmC con 14 taxones): es una referencia, no un factor exacto.

## codeml

Mejor réplica de cada modelo. LRT con 2 g. l.; q de Benjamini-Hochberg sobre los genes con la prueba completa.

| Gen | ω M0 | ω fondo | ω troncal Camelidae | ω troncal Bovidae | p (q) ramas | ω2 CmC fondo / Camelidae / Bovidae | p (q) CmC | ω troncal Camelidae con T4 |
|---|---|---|---|---|---|---|---|---|
| ACTL7A | 0.141 | 0.14 | 0.22 | 0.0519 | 0.138 (0.406) | 0.329 / 0.0617 / 0.0001 | 0.303 (0.489) | 0.22 |
| ACTL9 | 0.124 | 0.124 | 0.124 | 0.158 | 0.974 (1) | 0.241 / 0.237 / 0.154 | 0.389 (0.511) | 0.125 |
| ATP2A2 | 0.0334 | 0.034 | 0.0261 | 0.0001 | 0.594 (0.831) | 3.33 / 1.1 / 19.3 | 0.00305 (0.016) | 0.0262 |
| ATP2B1 | 0.0186 | 0.0178 | 0.0412 | 0.0001 | 0.13 (0.406) | 0.261 / 0.39 / 0.457 | 0.604 (0.746) | 0.0382 |
| CALM1 | 0.0001 | 0.0001 | 0.0001 | 0.0001 | 1 (1) | 0 / 0 / 0.0001 | 1 (1) | 0.0001 |
| CAMK2G | 0.0124 | 0.0123 | 0.0153 | 0.0001 | 0.916 (1) | 0 / 0.00555 / 0.0261 | 0.123 (0.292) | 0.0149 |
| CCNB1 | 0.148 | 0.148 | 0.167 | 0.0001 | 0.389 (0.628) | 0 / 0.0273 / 0.0974 | 0.125 (0.292) | 0.166 |
| CDC20 | 0.049 | 0.05 | 0.0366 | 0.0001 | 0.288 (0.604) | 0.162 / 0.174 / 0.0001 | 0.00188 (0.016) | 0.0389 |
| CDK1 | 0.028 | 0.0272 | 0.0279 | 0.292 | 0.334 (0.628) | 0.012 / 0.0151 / 0.0171 | 0.963 (1) | 0.0278 |
| FBXO43 | 0.365 | 0.366 | 0.346 | 0.523 | 0.916 (1) | 0.345 / 0.418 / 0.202 | 0.311 (0.489) | 0.347 |
| ITPR1 | 0.0117 | 0.012 | 0.00423 | 0.0181 | 0.0251 (0.264) | 0.193 / 0.0615 / 0.109 | 0.0266 (0.0797) | 0.00425 |
| ITPR2 | 0.0341 | 0.0348 | 0.0226 | 0.0383 | 0.145 (0.406) | 0.234 / 0.226 / 0.171 | 0.735 (0.857) | 0.0233 |
| ITPR3 | 0.0187 | 0.0189 | 0.0111 | 0.0412 | 0.0611 (0.406) | 0.179 / 0.0898 / 0.116 | 0.0186 (0.0783) | 0.0107 |
| MARCKS | 0.169 | 0.167 | 0.169 | 999 | 0.0991 (0.406) | 0.306 / 0.294 / 0.354 | 0.961 (1) | 0.168 |
| ORAI1 | 0.0396 | 0.0394 | 0.0439 | 0.0001 | 0.971 (1) | 0.175 / 0.282 / 0.289 | 0.349 (0.489) | 0.0445 |
| PLCZ1 | 0.357 | 0.362 | 0.264 | 1.06 | 0.241 (0.562) | 3.06 / 2 / 1.44 | 0.328 (0.489) | 0.266 |
| PLK1 | 0.0358 | 0.0356 | 0.0284 | 0.0891 | 0.447 (0.671) | 0.211 / 0.15 / 0.365 | 0.301 (0.489) | 0.0285 |
| STIM1 | 0.0612 | 0.0601 | 0.112 | 0.0001 | 0.155 (0.406) | 0.364 / 1.16 / 0.0376 | 0.00276 (0.016) | 0.112 |
| STIMATE | 0.0609 | 0.0609 | 0.0605 | 0.0001 | 1 (1) | 0.409 / 0.124 / 0.0001 | 0.191 (0.402) | 0.0662 |
| WBP2NL | 0.597 | 0.588 | 0.909 | 0.357 | 0.363 (0.628) | 4.04 / 2.9 / 0.369 | 0.024 (0.0797) | 0.91 |
| WEE2 | 0.382 | 0.385 | 0.261 | 999 | 0.00956 (0.201) | 0.293 / 0.0681 / 0.458 | 0.000798 (0.016) | 0.259 |

Réplicas con lnL distinto en más de 0.01: 22: WBP2NL ramas_T1 (1.62), ITPR2 M2a_rel (42.74), ITPR1 CmC (85.64), ITPR3 CmC (183.84), ITPR3 M2a_rel (182.56), ATP2B1 CmC (8.14), ATP2B1 M2a_rel (7.64), ATP2A2 CmC (10.71), ATP2A2 M2a_rel (5.56), PLCZ1 CmC (15.62), PLCZ1 M2a_rel (18.87), PLK1 CmC (32.58), PLK1 M2a_rel (31.38), WEE2 CmC (8.56), WEE2 M2a_rel (1.96), CAMK2G CmC (5.17), CAMK2G M2a_rel (3.07), CDC20 CmC (19.26), CCNB1 CmC (0.42), ORAI1 CmC (52.70), CDK1 CmC (3.39), WBP2NL M2a_rel (13.54)

## RELAX (prueba: Camelidae; referencia: Bovidae)

k < 1: relajación en Camelidae respecto de Bovidae; k > 1: intensificación.

| Gen | Estado | k | LRT | p | q (BH) | Segundos |
|---|---|---|---|---|---|---|
| WBP2NL | ok | 0.245 | 3.48 | 0.0622 | 0.311 | 5617 |
| CALM1 | ok | 1.36 | -1.38e-07 | 1 | 1 | 3355 |
| STIMATE | ok | 1.01 | 0.00067 | 0.979 | 1 | 4939 |
| CDK1 | ok | 0.951 | 0.00526 | 0.942 | 1 | 2905 |
| ORAI1 | ok | 1.57 | 1.5 | 0.221 | 0.552 | 5716 |
| MARCKS | fallo_rc1 |  |  |  |  | 1 |
| ACTL9 | ok | 0.848 | 0.688 | 0.407 | 0.678 | 4211 |
| CCNB1 | ok | 1.08 | 0.0539 | 0.816 | 1 | 3636 |
| ACTL7A | ok | 0.725 | 2.8 | 0.0945 | 0.315 | 4172 |
| CDC20 | ok | 0.261 | 4.17 | 0.0411 | 0.311 | 4658 |
| CAMK2G | ok | 0.793 | 0.919 | 0.338 | 0.675 | 4793 |
| WEE2 | cortado_por_tiempo |  |  |  |  | 4172 |
| PLK1 | cortado_por_tiempo |  |  |  |  | 2225 |
| PLCZ1 | no_iniciado |  |  |  |  |  |
| FBXO43 | no_iniciado |  |  |  |  |  |
| STIM1 | no_iniciado |  |  |  |  |  |
| ATP2A2 | no_iniciado |  |  |  |  |  |
| ATP2B1 | no_iniciado |  |  |  |  |  |
| ITPR3 | no_iniciado |  |  |  |  |  |
| ITPR1 | no_iniciado |  |  |  |  |  |
| ITPR2 | no_iniciado |  |  |  |  |  |

Es un piloto: los q se calculan solo sobre los genes terminados y cambiarán con la corrida completa.
