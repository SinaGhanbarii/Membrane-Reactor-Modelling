# B2: QR claim decision (4 December 2026)

Status: decided by Sina on 4 Dec 2026 after my recommendation. Evidence labels: model result (Sina's runs, uncalibrated), my reading, hypothesis (mine, unverified).

## 1. The two claims (wording is mine; Sina did not recall a written claim B)

- **Claim A.** For the conditions studied, the 1D model reproduces a 2D model's outlet CO conversion and H2 recovery within x % and the mean bed temperature within y degC. Needs a 2D run of our own case. Literature support is weak: Lundin 2023 is a 1 % criterion for isothermal dehydrogenation-type cases; Marin 2012's direct 1D-versus-2D comparison appears to be for the fixed bed without membrane (my reading, caption unchecked). The tolerance would be our own result.
- **Claim B (inferred label).** The 1D model is trustworthy in a stated regime and not outside it. Basis: kinetic sensitivity (26 Nov: at 673 K and above in a near-adiabatic bed X_CO is 0.79-0.83 and the same to within 0.003 for every rate law and scale; below about 650 K or isothermal it depends strongly on the rate scale), permeance scan, A7 map, regime labels. Model results, uncalibrated.

## 2. Decision

- Both A and B are QR claims, with B committed and A conditional on the 2D comparison finishing (Sina: possible if he works hard, with a 30 Apr deadline).
- B is the committed claim: it needs no 2D run or rig data. Label it as a model result, uncalibrated, validated only against Hla 2015 and Augustine at steady state. Define "trustworthy" numerically (for example, X_CO insensitive to the rate law within a stated tolerance) and state the rate-scale range it holds over.
- A is a conditional claim with a pre-written fallback: if the 2D comparison is not finished by the cut-off below, A is reported as the aim and the design of the 2D stage, not as a result.
- Do not claim "no non-isothermal dynamic model" (Koc 2011b, Bittanti 2013 and 2014, Georgis exist). The defensible gap is validation against measured transients, limited to the papers read, until B4 is done.

## 3. Dates

- Gantt: M2 target QR finished 16 Apr; M3 submission deadline 30 Apr (assumed; confirm with the PGR Progression Team and supervisors). Supervisor review round F4 5-14 Apr; final edits F5 12-16 Apr; results draft F3 22 Mar-9 Apr.
- 2D chain in the Gantt: C1 1-12 Feb, C2 8 Feb-5 Mar, C3 22 Feb-12 Mar, C4 8-19 Mar, go/no-go M4 26 Feb (proposed, not agreed).
- Overlap risk (my reading of the Gantt): the 2D chain overlaps rig commissioning and the campaign (D3 8 Feb-5 Mar, D4 8 Mar-2 Apr), calibration and validation (E1, E2) and the F2 drafting (1 Feb-19 Mar). The rig date (M1, assumed Feb) is unconfirmed. If the rig slips into March, A is the claim most at risk.
- Proposed cut-off for A (hypothesis, to agree with supervisors): comparison results in hand by about 19 Mar (C4 end), and in any case early enough for the F4 review round on 5 Apr. Decide at the 26 Feb go/no-go.

## 3a. Confirmed by Sina (4 Dec, 11:27)

Sina confirmed three points: (1) B is the committed claim and A conditional, with a fallback wording written in advance; (2) a cut-off of about 19 Mar for the A comparison, with the 26 Feb go/no-go; (3) the 30 Apr deadline needs confirming. Points 1 and 2 are Sina's decision, still to be agreed with the supervisors. The 30 Apr date itself is not yet verified with the PGR Progression Team or the supervisors.

## 4. Open

- Confirm the 30 Apr deadline.
- Agree the 26 Feb go/no-go and the cut-off with supervisors.
- Write the numerical definition of "trustworthy" for B (next task).
- B4 novelty search to turn gap wording into claims about the literature at large.

## 5. Draft wording of claim B and conditions (4 Dec 2026)

Sina agreed the label "parameter-robust regime, within the model's assumptions" and asked for a draft. Keep "valid" or "trustworthy" for after rig data (E2) and the 1D-versus-2D comparison (A). Draft (template; the bracketed items are not yet determined):

> Claim B (parameter-robust regime). For the base case (M7 membrane, 4.5 bar), the 1D model is used only inside a regime in which its CO conversion, H2 recovery and peak bed temperature are parameter-robust: each varies by less than [tau_X], [tau_R] and [tau_T] respectively across the plausible range of the uncertain inputs (rate scale 0.2-0.4 of the printed G2 law; wall from adiabatic to cooled with U = 0.5-4 W m-2 K-1; membrane permeance 0.03-3 times the M7 value), with no extrapolation flags and no change of regime label. The regime is mapped over inlet temperature, flow and catalyst loading, and its edges are reported: near the ignition boundary, where the outcome depends on heat loss and on catalyst loading per flow, and below about 650 K, where conversion depends strongly on the rate scale. These are model results from the 1D steady-state model, uncalibrated; the model was benchmarked against Hla et al. (2015) with two parameters (rate scale and U) tuned on the same runs, which is not validation. The claim does not establish agreement with experiment, which the rig campaign (E1-E2) tests, or adequacy of the 1D form, which the 1D-versus-2D comparison (claim A) tests.

Conditions before the paragraph can carry numbers:
1. Equilibrium check: compare X_CO with the equilibrium value at the outlet temperature for every case (wgs_equilibrium.m). My reading is that the 0.79-0.83 plateau at 673 K and above (adiabatic) may be equilibrium-limited, which would make the insensitivity to the rate law trivial; unchecked.
2. Cooled-wall runs (U 2-4) at the scaled rates: not yet run.
3. H2 recovery and peak-temperature sensitivities: the 0.003 result is for X_CO only.
4. Tolerances tau_X, tau_R, tau_T from the rig's measurement uncertainty (placeholder for discussion, my numbers: 0.05, 0.05, 25 K).

## 6. Consequence for the rig plan (hypothesis)

Where outputs are insensitive to the rate law, rig data cannot calibrate the rate. So choose rig points by what each tests: points where the rate-scale sensitivity of X_CO is large and the U sensitivity small calibrate the rate; points in the robust regime check the thermal, equilibrium and permeation parts; points near the ignition boundary confound rate scale and U and carry a temperature risk (adiabatic peaks of 505-590 C in the A7 runs against a vendor limit of 470-480 C), so they are not first choices. Feeds D2 (experiment design and safety review) and D5.
