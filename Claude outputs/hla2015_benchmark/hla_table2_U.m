% hla_table2_U.m  Fit the wall U to Hla 2015 Table 2 (inert N2 + steam, 350 C in, 1 in shell, 780 mm).
% For each run, finds the U that reproduces the measured heat loss. Not yet run by the author.
setup_paths
p = load_params;

N2_Lmin    = [4 6 8 10 12];
steam_gmin = [6.46 9.69 12.92 16.16 19.39];
Q_meas     = [34.1 37.9 41.0 44.2 45.3];     % W, Table 2

L = 0.78;  Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;

U_fit = zeros(1, 5);  Q_chk = zeros(1, 5);  T_out = zeros(1, 5);
for k = 1:5
    F_N2  = N2_Lmin(k) / 60 / 22.414;
    F_H2O = steam_gmin(k) / 18.015 / 60;
    F_in  = [1e-9; F_H2O; 0; 0; 0; F_N2];       % CO, H2O, CO2, H2, CH4, N2
    loss = @(U) heat_loss(p, F_in, L, Dm, Ds, eps, U);
    U_fit(k) = fzero(@(U) loss(U) - Q_meas(k), [0.3 10]);
    [Q_chk(k), T_out(k)] = loss(U_fit(k));
end
table(N2_Lmin', steam_gmin', Q_meas', U_fit', T_out' - 273.15, 'VariableNames', {'N2_Lmin', 'steam_gmin', 'Q_meas_W', 'U_fit', 'T_out_C'})

function [Q, Tout] = heat_loss(p, F_in, L, Dm, Ds, eps, U)
    ov = struct('T_in', 350 + 273.15, 'P_in', 16.01e5, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, ...
                'eps', eps, 'w_cat', 0, 'law', 'G2', 'wall', 'cooled', 'U', U, 'T_wall', 293.15, 'perm_scale', 0);
    out = run_case(p, ov);
    Q = trapz(out.sol.z, out.profile.Qwall);   % W, assuming Qwall is W per metre of bed
    Tout = out.sol.T(end);
end
