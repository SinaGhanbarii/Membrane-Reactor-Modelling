# Rig experiment design: how to choose operating points (4 December 2026)

Purpose: a reference for D2 (experiment design and safety review), D5 (heat-loss test and flux point at 4-5 bar) and E1/E2 (calibration and validation). Written when claim B (parameter-robust regime) was settled in `planning/b2-qr-claim-decision-2026-12-04.md`. Everything here is a hypothesis from the model results in the benchmark and A7 notes (uncalibrated, 1D, steady state), not a tested plan; whether the rig can run each step is not established. Evidence labels: model result, my reading, hypothesis.

## 1. Principle

Where the model's outputs are insensitive to the rate law, rig data cannot calibrate the rate there. So the robust regime of claim B and the rig's calibration regime are largely complementary. Choose each rig point by what it can test.

## 2. Three kinds of point

| Kind | Where it sits (from the model) | What the data test | Notes |
|---|---|---|---|
| Rate-calibrating | X_CO sensitive to the rate scale, not to U | The rate scale (and so the kinetics) | The only points where kinetic data are informative. Below about 650 K or isothermal results depend strongly on the rate scale (26 Nov sensitivity, model result) |
| Model-checking | Robust regime: outputs insensitive to the rate law (for example adiabatic at 673 K and above, X_CO 0.79-0.83 within 0.003 across rate laws and scales, X_CO only) | Thermal, equilibrium and permeation parts of the model | Check first whether this plateau is equilibrium-limited (compare X_CO with equilibrium at the outlet temperature); if so the test is of equilibrium and heat balance, not of the model's kinetics |
| Ignition-boundary | Narrow range of UA/(F cp) where peak T falls to the inlet value while X_CO falls more slowly (A7); X_CO can swing from 0.90 to 0.27 | Rate scale and U together (confounded) | Not a first choice. Risk below |

## 3. Safety and confounding

- A7 adiabatic peaks on the register feed: 505-511 C (623 K inlet), 551 C (673 K), 590 C (723 K) at 2.2 mmol/s; 372-407, 505-545 and 585-586 C at 8.8 mmol/s. The vendor maximum for the Hla catalyst is 470-480 C (Hla 2015, citing the 2009 kinetics paper); the H2SITE catalyst is unknown and assumed Fe-Cr. Treat these as a flag for the safety review (D2), not as a rig prediction.
- Near the ignition boundary the rate scale and U cannot be separated by the reacting runs alone (benchmark: f and U lie on a line). Separate them first with the inert heat-loss test (N2, as in Hla 2015, which also gives an upper bound for U) and the H2/N2 permeation test.
- UA/(F cp) alone does not collapse the A7 results; catalyst loading per flow (a Damkohler-type group) is also needed. Use both groups when choosing points.

## 4. Sequence (the calibration ladder from B1, section 2)

1. Inert N2 heat-loss test: wall coefficient U.
2. H2/N2 permeation (catalyst inert for this mixture): permeance, activation energy and n; flux point at 4-5 bar (D5).
3. Reactive WGS runs: rate scale, with U and permeance fixed. Pick points of kind 1 above; use kind 2 to check the rest.
Metrics: X_CO, H2 recovery, outlet temperature and the three bed thermocouples (TT0105.1 to .3), which show which side of the ignition boundary the rig is on.

## 5. What to compute before choosing points

A table of each candidate operating point against: spread of X_CO, H2 recovery and peak T across rate scale (0.2-0.4 of G2); across U (adiabatic, 0.5-4 W m-2 K-1); across permeance (0.03-3 times M7); approach to equilibrium; and distance to the ignition boundary. Use the A7 (252 cases) and kinetic sensitivity (116 cases) CSVs. Still to run: cooled wall (U 2-4) at the scaled rates; H2 recovery and peak T sensitivities (the 0.003 result is for X_CO only). H2SITE-feed results stay local and out of project notes.

## 6. Open questions that change the choice

- The real bed inlet temperature and the real rate scale (A7: the outcome depends strongly on both).
- Measurement uncertainty of the rig instruments (sets the tolerances for claim B and what a point can resolve).
- The vessel insulation and measured heat loss (questions are in the draft email to H2SITE).
- Rig availability (M1 assumed Feb, unconfirmed).
