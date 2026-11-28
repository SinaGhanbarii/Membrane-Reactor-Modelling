# Hla et al. (2015) benchmark: inputs and first-pass results

Source: Hla S.S., Morpeth L.D., Dolan M.D. (2015) Modelling and experimental studies of a water-gas shift catalytic membrane reactor. Chem. Eng. J. 276, 289-302.
Status: published, public data. First-pass results below come from an independent crude Python model (`hla_bench.py`), NOT from your MATLAB model. Treat as indicative.

## 1. Rig and conditions for Table 5 (membrane reactor tests)
| Item | Value | Where |
|---|---|---|
| Membrane | Pd/Ag 23 wt%, 3/8 in OD (9.525 mm), 540 mm long, 150 cm2, 0.1 mm thick | Sections 2.4, 3.1, 4.4 |
| Shell | 3/4 in (nominal) for the membrane runs; 1 in for blank-tube runs and the optimisation simulations. Inner diameter not stated in the text I read | Sections 4.2, 4.4 |
| Catalyst | 23.96 g HT-WGS catalyst mixed with 180 g inert, 500-850 um particles; W/F = 12.5 kg s per mol CO (computed) | Section 4.4, Table 6 |
| Feed | 4 L/min dry gas: CO 64.5 %, H2 33.0 %, CO2 2.5 %; steam:carbon 3 | Table 3, Section 4.4 |
| Flow basis | Standard L/min at 0 C: 6.46 g/min steam equals S:C 3 at 4 L/min dry gas (checked) | Table 2 |
| Pressure | 15 bar(g) = 16.01 bar abs | Table 3 |
| Inlet temperature | 413, 376, 357 C (at TC01) | Table 5 |
| Permeate | pure H2, 1 atm (runs b) or "vacuum" (runs c; vacuum level not found) | Section 4.4 |
| Membrane law | J = Pe/d (p_ret^0.5 - p_perm^0.5); Pe = Pe0 exp(-E/RT); Pe0 = 7.73e-7 mol m m-2 s-1 Pa-0.5; E = 22 028 J/mol; n = 0.5 | Section 2.4 |
| Equilibrium constant | Twigg: K = exp[Z(Z(0.63508 - 0.29353 Z) + 4.1778) + 0.31688], Z = 1000/T - 1 | Eq. 3 |

## 2. Measured results (Table 5)
| Run | Mode | Tin (C) | Average CO conversion (%) | H2 permeated (L/min) | H2 yield (%) |
|---|---|---|---|---|---|
| 1a | no separation | 413 | 92.2 | 0 | 0 |
| 1b | membrane, no vacuum | 413 | 95.2 | 1.25 | 34.8 |
| 1c | membrane, vacuum | 413 | 95.7 | 1.55 | 43.0 |
| 2a | no separation | 376 | 87.4 | 0 | 0 |
| 2b | membrane, no vacuum | 376 | 92.8 | 0.95 | 26.9 |
| 2c | membrane, vacuum | 376 | 92.4 | 1.22 | 34.6 |
| 3a | no separation | 357 | 25.5 | 0 | 0 |
| 3b | membrane, no vacuum | 357 | 26.2 | 0.34 | 17.5 |
| 3c | membrane, vacuum | 357 | 27.2 | 0.54 | 27.4 |

H2 yield (Eq. 7) = H2 out permeate / (H2 out retentate + H2 out permeate). "Average CO conversion" is not defined further in the text I read.

## 3. Heat-loss calibration data (Table 2, N2 + steam, no reaction, 350 C in)
1 in shell, 780 mm: N2 4/6/8/10/12 L/min; steam 6.46/9.69/12.92/16.16/19.39 (g/min); TC14 (end) 238.1/267.1/283.1/293.5/302.0 C; heat loss 34.1/37.9/41.0/44.2/45.3 W.
3/4 in shell: N2 3.6/4/6/8/10 L/min; steam 5.82/6.46/9.69/12.92/16.16; TC14 224.5/233.2/264.0/283.3/298.3 C; heat loss 34.4/35.7/39.6/40.5/40.7 W.
Thermocouples are 14 K-type on the shell wall, every 60 mm (not gas temperature).

## 4. Crude-model assumptions (NOT from the paper)
Constant Cp at about 650 K, constant dH = -40 kJ/mol, ambient 293.15 K, one wall-loss coefficient UA = 0.166 W/K/m fitted to the 4 L/min inert point, no pressure drop, no radial gradients, rate scaled by f.

## 5. First-pass results
No-separation X_CO (%) at Tin 413 / 376 / 357 C, measured 92.2 / 87.4 / 25.5:
- G2 (kPa), f = 1: 89.1 / 90.6 / 91.3 (Tmax 538-598 C), does not reproduce the 357 C point
- G2 x 0.20: 88.2 / 79.6 / 29.0
- K1 (mol cm-3), f = 1: 89.3 / 90.9 / 91.7
- K1 x 0.05: 88.3 / 88.7 / 43.7; K1 x 0.04: 88.0 / 73.8 / 26.4
Membrane runs b at G2 x 0.20: permeate 1.56 / 0.81 / 0.33 L/min (measured 1.25 / 0.95 / 0.34).
The rate scale was tuned to the "a" data, so those matches are not validation.

## 6. To do in your MATLAB model
1. Calibrate the wall-loss term on Table 2 (inert) first.
2. Run 1a-3a (membrane off) with K1 and G2 and find the rate scale that reproduces the 357/376 C step.
3. Run 1b-3b with M8 parameters and compare the permeate flows.
4. Find the vacuum level for runs c before testing them.
5. Digitise Fig. 14 (axial temperature) and Fig. 15 (CO conversion profile) for profile comparisons.
6. Check the direction of the 22x K1 unit ambiguity in your notes against the K1 scale found here.
