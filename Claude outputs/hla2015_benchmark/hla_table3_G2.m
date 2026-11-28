% hla_table3_G2.m  Hla 2015 Table 3 series (WGS only, 350 C, 16.01 bar abs, 9.5 wt % catalyst) with the printed G2 rate.
% Not yet run by the author. Compare the printed table with Fig. 6 of Hla 2015, read by eye (about 12 % or less).
% Assumptions I made: 25.4 mm shell, membrane tube present but permeation off, U from the inert fit.
% Which flows go with which bed length is not taken from the paper, so every combination is run.
setup_paths
p = load_params;

law   = 'G2';
pairs = [1 2.1; 0.34 3.5];            % [f, U] pairs: printed rate, and the f-U pair that fits the ignition runs
L_mm  = [200 450 780];
W_g   = [3.22 7.25 12.18];            % g catalyst for each length
flows = [4 6 8 10];                   % L/min dry gas at 0 C
Tin   = 350 + 273.15;

Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');
A_bed = pi/4 * (Ds^2 - Dm^2);

rows = [];
for k = 1:numel(L_mm)
    L = L_mm(k) / 1000;
    for q = flows
        n_dry = q / 60 / 22.414;
        F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
        F_in = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];
        X = zeros(1, size(pairs, 1));
        for m = 1:size(pairs, 1)
            f = pairs(m, 1);  U = pairs(m, 2);
            w_cat = f * W_g(k) * 1e-3 / ((1 - eps) * rho_p * A_bed * L);
            ov = struct('T_in', Tin, 'P_in', 16.01e5, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, ...
                        'eps', eps, 'w_cat', w_cat, 'law', law, 'wall', 'cooled', 'U', U, 'T_wall', 293.15, 'perm_scale', 0);
            out = run_case(p, ov);
            X(m) = 100 * out.summary.X_CO;
            Tmax(m) = max(out.sol.T) - 273.15;
        end
        rows = [rows; L_mm(k), W_g(k), q, X, Tmax];
    end
end
T = array2table(rows, 'VariableNames', {'L_mm', 'W_cat_g', 'flow_Lmin', 'X_f1_U2p1', 'X_f034_U3p5', 'Tmax_f1_C', 'Tmax_f034_C'})
disp('Compare with Hla 2015 Fig. 6. If f = 1 matches (about 12 % or less), the printed rate is fine at 350 C and the problem is at 376-413 C.')
