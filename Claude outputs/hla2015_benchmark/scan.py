import hla_bench as H
W, L = 23.96, 0.54
meas = {413: 92.2, 376: 87.4, 357: 25.5}
for name, rate in (("G2", H.rate_G2), ("K1", H.rate_K1)):
    for UA in (0.166, 0.33):
        print("\n== %s, UA %.3f W/K/m: no-separation X_CO (%%) vs rate scale f   [measured 413/376/357 = 92.2 / 87.4 / 25.5]" % (name, UA))
        print("   f     413     376     357    Tmax(357)")
        for f in (1, 0.5, 0.3, 0.2, 0.1, 0.05, 0.02):
            r = lambda T, P, y, f=f: f * rate(T, P, y)
            out = {T: H.run(T, r, UA, L, W) for T in (413, 376, 357)}
            print("  %5.2f  %5.1f   %5.1f   %5.1f   %4.0f" % (f, *(100 * out[T]['X'] for T in (413, 376, 357)), out[357]['Tmax']))
