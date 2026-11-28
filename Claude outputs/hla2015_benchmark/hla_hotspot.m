% hla_hotspot.m  Peak gas temperature in the Hla 2015 runs 1a-3a (membrane off), against the 450 C fit window
% and the vendor's 470 C activity-loss warning. Not yet run by the author.
% Pairs of [f, U] are the printed rate and four pairs along the line that reproduces the 376 C run.
setup_paths
p = load_params;

law   = 'G2';
pairs = [1 2.1; 0.26 2.5; 0.30 3.0; 0.34 3.5; 0.38 4.0];
Tin_C = [357 376 413];
W_cat = 23.96e-3;
L = 0.54;  Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');
A_bed = pi/4 * (Ds^2 - Dm^2);

n_dry = 4 / 60 / 22.414;
F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
F_in = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];

rows = [];
for m = 1:size(pairs, 1)
    f = pairs(m, 1);  U = pairs(m, 2);
    w_cat = f * W_cat / ((1 - eps) * rho_p * A_bed * L);
    for k = 1:3
        ov = struct('T_in', Tin_C(k) + 273.15, 'P_in', 16.01e5, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, ...
                    'eps', eps, 'w_cat', w_cat, 'law', law, 'wall', 'cooled', 'U', U, 'T_wall', 293.15, 'perm_scale', 0);
        out = run_case(p, ov);
        T = out.sol.T - 273.15;  z = 1000 * out.sol.z;
        [Tpk, i] = max(T);
        rows = [rows; f, U, Tin_C(k), 100 * out.summary.X_CO, Tpk, z(i), ...
                100 * mean(T > 450), 100 * mean(T > 470)];
    end
end
T = array2table(rows, 'VariableNames', {'f', 'U', 'Tin_C', 'X_CO', 'Tpeak_C', 'z_peak_mm', 'pct_bed_above_450C', 'pct_bed_above_470C'})
disp('Fit window of the G2 law: 360-450 C. Vendor warning: possible activity loss above 470 C (Hla 2009).')
