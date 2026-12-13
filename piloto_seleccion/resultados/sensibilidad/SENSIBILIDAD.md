# Pruebas de sensibilidad de *STIM1* y *WEE2*

Generado por `scripts/a22_resumir_sensibilidad.py`. Preparación en `scripts/a21_preparar_sensibilidad.py`; ejecución en `scripts/a21_sensibilidad_wsl.sh`; registro en `piloto_seleccion/sensibilidad/registro/`. Motivo: revisión de sitios (`resultados/sitios/SITIOS.md`; LEEME, sección 6c).

```
inicio: 2026-12-13 13:13:44 -05   tope: 2026-12-14 01:13:44 -05
colas: codeml 10 procesos de 1 hilo; HyPhy 3 trabajos de 4 hilos
sistema: Linux 6.18.58.1-microsoft-standard-WSL2 x86_64; 24 nucleos; 15 GB de RAM
codeml: PAML 4.10.10 (sha256 5e43b591910b5627)
hyphy: HYPHY 2.5.103(MP) for Linux on x86_64 x86 SSE4 SIMD zlib (v1.3.2)
fin: 2026-12-13 14:35:33 -05 (81 min)
inicio: 2026-12-13 14:43:34 -05   tope: 2026-12-13 18:43:34 -05
colas: codeml 6 procesos de 1 hilo; HyPhy 1 trabajos de 4 hilos
sistema: Linux 6.18.58.1-microsoft-standard-WSL2 x86_64; 24 nucleos; 15 GB de RAM
codeml: PAML 4.10.10 (sha256 5e43b591910b5627)
hyphy: HYPHY 2.5.103(MP) for Linux on x86_64 x86 SSE4 SIMD zlib (v1.3.2)
fin: 2026-12-13 14:59:18 -05 (15 min)
```

## 1. *STIM1* sin *Vicugna pacos*

**Modelo C de clados frente a M2a_rel** (mejor de 5 réplicas; 2 g. l.):

| | Con alpaca (33 taxones) | Sin alpaca (32) |
|---|---|---|
| LRT | 11.79 | 8.47 |
| p | 0.00276 | 0.0145 |
| ω2 fondo / Camelidae / Bovidae | 0.364 / 1.16 / 0.0376 | 0.292 / 0.654 / 0.00086 |
| Sitios en la clase divergente | 9.9 % | 12.0 % |
| Réplicas en el óptimo (CmC / M2a_rel) | 4/5 / 5/5 | 4/5 / 4/5 |

El p con alpaca es el de la corrida principal sin corregir; allí el q de BH sobre 21 genes era 0.016.

**RELAX** (Camelidae frente a Bovidae):

| | Con alpaca | Sin alpaca |
|---|---|---|
| k | 0.452 | 0.502 |
| LRT | 13.32 | 10.96 |
| p | 0.000262 | 0.000933 |

Distribución de ω sin alpaca. Camelidae: 0.119 (22.0 %), 0.126 (77.8 %), 1.65 (0.2 %). Bovidae: 0.0145 (22.0 %), 0.0161 (77.8 %), 2.73 (0.2 %).

## 2. *WEE2*: Bovidae como grupo de prueba

**RELAX** (prueba: las 15 ramas de Bovidae; referencia: *Cervus*, *Odocoileus*, troncal de Cervidae, *Giraffa* y *Moschus*):

- k = 0.455, LRT = 6.02, p = 0.0141. k < 1: relajación en Bovidae; k > 1: intensificación.
- Distribución de ω. Bovidae: 0.565 (22.4 %), 0.594 (77.6 %), 1 (0.0 %). Demás rumiantes: 0.285 (22.4 %), 0.318 (77.6 %), 1.01 (0.0 %).

**aBSREL** en las ramas de Bovidae: 13 probadas (aBSREL borró por longitud cero 2 de las 15 marcadas, internas de *Bos*); 1 con p corregido ≤ 0.05. Cambios N y S: sustituciones no sinónimas y sinónimas de la rama según la reconstrucción ancestral que da aBSREL.

| Rama | Clado | p corregido | p sin corregir | LRT | ω (proporción) | Cambios N / S |
|---|---|---|---|---|---|---|
| Node11 | troncal de Bovidae | 7.12e-09 | 5.48e-10 | 40.40 | 4.92e+15 (100.0 %) | 7 / 0 |
| Bison_bison | Bison bison | 1 | 0.293 | 0.69 | 1e+10 (100.0 %) | 1 / 0 |
| Node13 | troncal de Bison + Bos | 1 | 0.42 | 0.14 | 1.2 (100.0 %) | 17 / 6 |
| Bos_grunniens | Bos grunniens | 1 | 0.466 | 0.03 | 1.24 (100.0 %) | 3 / 1 |
| Bison_bonasus | Bison bonasus | 1 | 1 | 0.00 | 0 (100.0 %) | 0 / 1 |
| Bos_indicus | Bos indicus | 1 | 1 | 0.00 | 0.309 (100.0 %) | 3 / 4 |
| Bos_taurus | Bos taurus | 1 | 1 | 0.00 | 0.206 (100.0 %) | 1 / 2 |
| Bubalus_bubalis | Bubalus bubalis | 1 | 1 | 0.00 | 0.466 (100.0 %) | 14 / 11 |
| Capra_hircus | Capra hircus | 1 | 1 | 0.00 | 0.186 (100.0 %) | 3 / 6 |
| Node12 | troncal de Bison + Bos + Bubalus | 1 | 1 | 0.00 | 0.602 (100.0 %) | 7 / 4 |
| Node19 | troncal de Bison | 1 | 1 | 0.00 | 0.414 (100.0 %) | 1 / 1 |
| Node23 | troncal de Capra + Ovis | 1 | 1 | 0.00 | 0.569 (100.0 %) | 16 / 11 |
| Ovis_aries | Ovis aries | 1 | 1 | 0.00 | 0.529 (100.0 %) | 9 / 7 |

Cambios en Node11 (troncal de Bovidae), con el residuo actual de los bóvidos y de los demás rumiantes. Marcas: tramos aberrantes o de marco de algún rumiante (`alineamientos/tramos_*.csv`).

| Codón | Antes → después | Bovidae hoy | Demás rumiantes | Marcas |
|---|---|---|---|---|
| 65 | CGT (R) → TGT (C) | Y5C3 | H1R1 |  |
| 255 | AAT (N) → ACT (T) | T8 | N4 |  |
| 302 | ATA (I) → GTA (V) | V8 | I4 |  |
| 363 | GTT (V) → GCT (A) | A8 | V4 |  |
| 436 | GCC (A) → ACC (T) | T8 | A3T1 |  |
| 543 | ACC (T) → GCC (A) | A8 | T3A1 |  |
| 562 | TCT (S) → ACT (T) | T5I2N1 | S3 |  |

### Modelo A de rama-sitio de codeml (troncal de Bovidae como primer plano)

Guiones `a23_preparar_ramasitio.py` y `a23_ramasitio_wsl.sh`. Modelo A (model = 2, NSsites = 2) con ω2 libre frente al mismo modelo con ω2 = 1 fijo; 3 réplicas de cada uno. Sin variación de la tasa sinónima entre sitios ni cambios múltiples, a diferencia de aBSREL.

- lnL: alternativa -11616.663, nula -11617.405; réplicas en el óptimo 2/3 y 3/3.
- **LRT = 1.48; p = 0.223 con χ² de 1 g. l.** (con la mezcla 50:50 de 0 y χ²₁, p = 0.112).
- Clases de sitios (0, 1, 2a, 2b): proporciones 0.000, 0.000, 0.656, 0.344; ω de fondo 0.116, 1, 0.116, 1; ω de primer plano 0.116, 1, 999, 999. Con p0 = p1 = 0 todo el gen cae en las clases 2a y 2b: en el fondo equivalen a las 0 y 1, y en la troncal de Bovidae todos los sitios toman ω2.
- Sitios con probabilidad posterior BEB > 0.5 de ω > 1 en la troncal de Bovidae (codón; residuo de *Homo sapiens*, la primera secuencia; probabilidad): 255 N (0.750), 302 I (0.746), 562 R (0.550).
