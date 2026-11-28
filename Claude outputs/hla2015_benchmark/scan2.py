import hla_bench as H
W, L = 23.96, 0.54
mb = {413: (95.2, 1.25, 34.8), 376: (92.8, 0.95, 26.9), 357: (26.2, 0.34, 17.5)}
ma = {413: 92.2, 376: 87.4, 357: 25.5}
for name, rate, f, UA in (("G2", H.rate_G2, 0.2, 0.166), ("G2", H.rate_G2, 0.25, 0.166), ("K1", H.rate_K1, 0.05, 0.166), ("K1", H.rate_K1, 0.04, 0.166)):
    r = lambda T, P, y: f * rate(T, P, y)
    print("\n== %s x %.2f, UA %.3f: a = no separation, b = membrane, 1 atm permeate (Pe0, E, n=0.5 from Hla 2015, 150 cm2, 0.1 mm)" % (name, f, UA))
    print("  Tin | a: X model/meas | b: X model/meas | permeate L/min model/meas | H2 yield %% model/meas")
    for T in (413, 376, 357):
        a = H.run(T, r, UA, L, W); b = H.run(T, r, UA, L, W, membrane=True)
        print("  %d |  %5.1f / %5.1f  |  %5.1f / %5.1f  |     %4.2f / %4.2f        |   %4.1f / %4.1f" % (T, 100*a['X'], ma[T], 100*b['X'], mb[T][0], b['perm_Lmin'], mb[T][1], b['yield_pct'], mb[T][2]))
