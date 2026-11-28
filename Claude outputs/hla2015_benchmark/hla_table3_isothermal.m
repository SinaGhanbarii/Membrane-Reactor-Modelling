% hla_table3_isothermal.m  Hla 2015 Table 3 series, printed G2 (f = 1), isothermal bed at 300, 325 and 350 C.
% Not yet run by the author. Removes the heat balance, so the result depends on the rate law alone.
% Measured X_CO (Fig. 6, read by eye): about 2.5-6 % at 200 mm, 5-10 % at 450 mm, 8-11 % at 780 mm.
setup_paths
p = load_params;

law   = 'G2';
T_C   = [300 325 350];
L_mm  = [200 450 780];
W_g   = [3.22 7.25 12.18];
flows = [4 6 8 10];

Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');
A_bed = pi/4 * (Ds^2 - Dm^2);

rows = [];
for k = 1:numel(L_mm)
    L = L_mm(k) / 1000;
    w_cat = W_g(k) * 1e-3 / ((1 - eps) * rho_p * A_bed * L);
    for q = flows
        n_dry = q / 60 / 22.414;
        F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
        F_in = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];
        X = zeros(1, numel(T_C));
        for m = 1:numel(T_C)
            ov = struct('T_in', T_C(m) + 273.15, 'P_in', 16.01e5, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, ...
                        'eps', eps, 'w_cat', w_cat, 'law', law, 'wall', 'isothermal', 'perm_scale', 0);
            out = run_case(p, ov);
            X(m) = 100 * out.summary.X_CO;
        end
        rows = [rows; L_mm(k), q, X];
    end
end
T = array2table(rows, 'VariableNames', {'L_mm', 'flow_Lmin', 'X_300C', 'X_325C', 'X_350C'})
