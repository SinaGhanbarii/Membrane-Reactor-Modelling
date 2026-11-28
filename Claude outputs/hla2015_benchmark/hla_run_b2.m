% hla_run_b2.m  Hla 2015 runs 1b-3b (Pd/Ag membrane, permeate H2 at 1 atm), two (f, U) sets per rate law.
% Set A: U from the Table 2 inert fit (2.5 W/m2/K). Set B: U = 3.5 from the reacting-run scans. Not yet run by the author.
% These runs were not used for fitting, so this is the first prediction test.
setup_paths
p = load_params;

isK1 = [0 1 0 1];
f    = [0.26 0.057 0.34 0.07];
U    = [2.5 2.5 3.5 3.5];
Tin_C = [357 376 413];
meas  = [26.2 0.34 17.5; 92.8 0.95 26.9; 95.2 1.25 34.8];      % X_CO %, H2 permeated L/min, H2 yield % (runs 3b, 2b, 1b)

W_cat = 23.96e-3;
L = 0.54;  Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');
A_bed = pi/4 * (Ds^2 - Dm^2);

n_dry = 4 / 60 / 22.414;
F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
F_in = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];
laws = {'G2', 'K1'};

rows = [];
for j = 1:4
    w_cat = f(j) * W_cat / ((1 - eps) * rho_p * A_bed * L);
    for k = 1:3
        ov = struct('T_in', Tin_C(k) + 273.15, 'P_in', 16.01e5, 'P_perm', 101325, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, ...
                    'eps', eps, 'w_cat', w_cat, 'law', laws{isK1(j) + 1}, 'membrane', 'M8', ...
                    'wall', 'cooled', 'U', U(j), 'T_wall', 293.15);
        out = run_case(p, ov);
        Fp = out.sol.Fp(end);
        rows = [rows; isK1(j), f(j), U(j), Tin_C(k), 100 * out.summary.X_CO, Fp * 22.414 * 60, 100 * Fp / (out.sol.F(end, 4) + Fp), meas(k, :)];
    end
end
T = array2table(rows, 'VariableNames', {'isK1', 'f', 'U', 'Tin_C', 'X_model', 'perm_Lmin_model', 'yield_model', 'X_meas', 'perm_Lmin_meas', 'yield_meas'})
