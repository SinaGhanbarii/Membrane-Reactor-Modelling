% hla_scan_shell.m  Does the shell inner diameter move the fitted rate scale f? Hla 2015 runs 1a-3a, membrane off.
% Not yet run by the author. For each shell ID and U, finds the G2 scale f at which the 376 C run reaches 87.4 %,
% then prints the 357 and 413 C conversions at that f. Needs hla2015_fig14_15_values.csv only if you add the plots.
setup_paths
p = load_params;

law    = 'G2';
Ds_mm  = [25.4 22 20 18];
Us     = [2.1 3.0 3.5];
fgrid  = 0.10:0.02:0.60;
W_cat  = 23.96e-3;  Tin_C = [357 376 413];  X_target = 87.4;
L = 0.54;  Dm = 0.009525;  eps = 0.40;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');

n_dry = 4 / 60 / 22.414;
F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
F_in = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];

rows = [];
for Ds = Ds_mm / 1000
    A_bed = pi/4 * (Ds^2 - Dm^2);
    for U = Us
        X376 = zeros(size(fgrid));
        for i = 1:numel(fgrid)
            X376(i) = runX(p, law, fgrid(i), U, 376 + 273.15, F_in, W_cat, rho_p, A_bed, L, Dm, Ds, eps);
        end
        j = find(X376(1:end-1) < X_target & X376(2:end) >= X_target, 1);
        if isempty(j), rows = [rows; 1000 * Ds, U, NaN, NaN, NaN, NaN]; continue, end
        f = interp1(X376(j:j+1), fgrid(j:j+1), X_target);
        rows = [rows; 1000 * Ds, U, f, ...
                runX(p, law, f, U, Tin_C(1) + 273.15, F_in, W_cat, rho_p, A_bed, L, Dm, Ds, eps), X_target, ...
                runX(p, law, f, U, Tin_C(3) + 273.15, F_in, W_cat, rho_p, A_bed, L, Dm, Ds, eps)];
    end
end
T = array2table(rows, 'VariableNames', {'Ds_mm', 'U', 'f_match', 'X357', 'X376', 'X413'})
disp('Measured X_CO: 25.5 / 87.4 / 92.2 %. NaN = the grid never crossed 87.4 % at 376 C.')

function X = runX(p, law, f, U, Tin, F_in, W_cat, rho_p, A_bed, L, Dm, Ds, eps)
w_cat = f * W_cat / ((1 - eps) * rho_p * A_bed * L);
ov = struct('T_in', Tin, 'P_in', 16.01e5, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, 'eps', eps, ...
            'w_cat', w_cat, 'law', law, 'wall', 'cooled', 'U', U, 'T_wall', 293.15, 'perm_scale', 0);
out = run_case(p, ov);
X = 100 * out.summary.X_CO;
end
