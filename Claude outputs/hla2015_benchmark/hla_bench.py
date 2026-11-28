"""Independent first-pass check of K1 and G2 against Hla et al. (2015) Table 2 (inert heat loss) and Table 5 (a: no separation, b: membrane, 1 atm permeate).
Approximations NOT from the paper: constant Cp at ~650 K, constant dH = -40 kJ/mol, ambient 293 K, no pressure drop, no radial gradients, wall-loss coefficient fitted to Table 2.
Flow basis: std L/min at 0 C (checked: 6.46 g/min steam = S:C 3 at 4 L/min dry gas)."""
import math
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
R = 8.314462618
CP = dict(CO=30.9, H2O=37.1, CO2=50.6, H2=29.4, N2=30.6)
DH = -40000.0
TAMB = 293.15

def Keq(T):                      # Twigg, Hla 2015 Eq. 3
    Z = 1000.0 / T - 1
    return math.exp(Z * (Z * (0.63508 - 0.29353 * Z) + 4.1778) + 0.31688)

def rate_G2(T, P, y):            # mol/g/s, p in kPa
    p = [P * v / 1000 for v in y]; pCO, pH2O, pCO2, pH2 = [max(x, 1e-12) for x in p]
    beta = pCO2 * pH2 / (pCO * pH2O * Keq(T))
    return 10 ** 0.659 * math.exp(-88000 / (R * T)) * pCO ** 0.9 * pH2O ** 0.31 * pCO2 ** -0.156 * pH2 ** -0.05 * (1 - beta)

def rate_K1(T, P, y):            # mol/g/s, c in mol/cm3 (inferred basis)
    c = P / (R * T) * 1e-6
    yCO, yH2O, yCO2, yH2 = [max(v, 1e-12) for v in y]
    beta = yCO2 * yH2 / (yCO * yH2O * Keq(T))
    return math.exp(26.1) * math.exp(-95000 / (R * T)) * (c * yCO) ** 1.1 * (c * yH2O) ** 0.53 * (1 - beta)

def run(Tin_C, rate, UA, L, Wtot, P=16.01e5, membrane=False, dry_Lmin=4.0, pperm=101325.0, area=0.015, d=1e-4, N2_inert=False):
    F = dry_Lmin / 22.414 / 60
    if N2_inert:
        n0 = dict(CO=0, H2O=6.46 / 18.015 / 60 * dry_Lmin / 4, CO2=0, H2=0, N2=F)
    else:
        carbon = F * (0.645 + 0.025)
        n0 = dict(CO=0.645 * F, H2O=3 * carbon, CO2=0.025 * F, H2=0.33 * F, N2=0)
    names = ['CO', 'H2O', 'CO2', 'H2', 'N2']
    y0 = [n0[k] for k in names] + [0.0, Tin_C + 273.15]
    def f(z, s):
        n = s[:5]; T = s[6]; nt = sum(n)
        y = [max(n[i], 0) / nt for i in range(4)]
        r = rate(T, P, y) * Wtot / L if not N2_inert else 0.0
        J = 0.0
        if membrane:
            pH2 = max(y[3] * P, 0)
            Pe = 7.73e-7 * math.exp(-22028 / (R * T))
            J = Pe / d * (math.sqrt(pH2) - math.sqrt(pperm)) * (area / L)
            J = max(J, 0)
        dn = [-r, -r, r, r - J, 0.0]
        cp = sum(n[i] * CP[names[i]] for i in range(5))
        dT = ((-DH) * r - UA * (T - TAMB)) / cp
        return dn + [J, dT]
    s = solve_ivp(f, [0, L], y0, method='LSODA', rtol=1e-8, atol=1e-14)
    n = s.y[:5, -1]; Tz = s.y[6]
    X = 1 - n[0] / n0['CO'] if n0['CO'] > 0 else 0
    return dict(X=X, Tout=Tz[-1] - 273.15, Tmax=Tz.max() - 273.15, perm_Lmin=s.y[5, -1] * 22.414 * 60,
                yield_pct=100 * s.y[5, -1] / (s.y[5, -1] + n[3]) if membrane else 0)

def calib():
    print("== Table 2, 1-inch shell, inert N2 + steam, 350 C in, 0.78 m: calibrate wall-loss coefficient UA (W/K/m)")
    meas = {4: 238.1, 6: 267.1, 8: 283.1, 10: 293.5, 12: 302.0}
    def err(UA): return run(350, None, UA, 0.78, 0, N2_inert=True, dry_Lmin=4)['Tout'] - meas[4]
    UA = brentq(err, 0.01, 2.0)
    print("   fitted UA = %.3f W/K/m from the 4 L/min point" % UA)
    for q, m in meas.items():
        print("   %2d L/min: model Tout %.1f C, measured %.1f C" % (q, run(350, None, UA, 0.78, 0, N2_inert=True, dry_Lmin=q)['Tout'], m))
    return UA

if __name__ == "__main__":
    UA = calib()
    W, L = 23.96, 0.54
    meas_a = {413: 92.2, 376: 87.4, 357: 25.5}
    meas_b = {413: (95.2, 1.25, 34.8), 376: (92.8, 0.95, 26.9), 357: (26.2, 0.34, 17.5)}
    for name, rate in (("G2 (kPa)", rate_G2), ("K1 (mol/cm3)", rate_K1)):
        for ua in (UA * 0.8, UA, UA * 1.2):
            print("\n== %s, UA %.3f W/K/m ==" % (name, ua))
            print("  Tin   | a: X_CO model / meas | Tmax | b: X_CO / H2 perm L/min / yield %   (meas: X, perm, yield)")
            for Tin in (413, 376, 357):
                a = run(Tin, rate, ua, L, W); b = run(Tin, rate, ua, L, W, membrane=True)
                print("  %d  | %5.1f / %5.1f | %5.0f | %5.1f / %4.2f / %4.1f   (%s)" % (Tin, 100 * a['X'], meas_a[Tin], a['Tmax'], 100 * b['X'], b['perm_Lmin'], b['yield_pct'], meas_b[Tin]))
