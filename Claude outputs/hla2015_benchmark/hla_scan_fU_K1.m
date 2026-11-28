% hla_scan_fU_K1.m  (K1 copy of hla_scan_fU) Scan rate scale f and wall U for Hla 2015 runs 1a-3a (membrane off).
% Prints outlet X_CO and the RMS gas-temperature error against Fig. 14 (read by eye), one row per (f, U).
% Not yet run by the author. Needs hla2015_fig14_15_values.csv on the path.
setup_paths
p = load_params;

law  = 'K1';
dTin = 0;                 % K, shift of the inlet gas temperature from the nominal Tin
fs   = 0.02:0.01:0.08;
Us   = [2.5 3 3.5 4];         % W/m2/K

W_cat = 23.96e-3;  Tin_C = [357 376 413];
L = 0.54;  Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');
A_bed = pi/4 * (Ds^2 - Dm^2);

n_dry = 4 / 60 / 22.414;
F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
F_in = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];

d = readtable('hla2015_fig14_15_values.csv', 'CommentStyle', '#');
Tcol = {'T_C_Run3a_Tin357', 'T_C_Run2a_Tin376', 'T_C_Run1a_Tin413'};

rows = [];
for f = fs
    w_cat = f * W_cat / ((1 - eps) * rho_p * A_bed * L);
    for U = Us
        X = zeros(1, 3);  r = zeros(1, 3);
        for k = 1:3
            ov = struct('T_in', Tin_C(k) + dTin + 273.15, 'P_in', 16.01e5, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, ...
                        'eps', eps, 'w_cat', w_cat, 'law', law, 'wall', 'cooled', 'U', U, 'T_wall', 293.15, 'perm_scale', 0);
            out = run_case(p, ov);
            X(k) = 100 * out.summary.X_CO;
            Tm = interp1(1000 * out.sol.z, out.sol.T - 273.15, d.z_mm);
            r(k) = sqrt(mean((Tm - d.(Tcol{k})).^2));
        end
        rows = [rows; f, U, X, r];
    end
end
T = array2table(rows, 'VariableNames', {'f', 'U', 'X357', 'X376', 'X413', 'rmsT357', 'rmsT376', 'rmsT413'})
disp('Measured X_CO: 25.5 / 87.4 / 92.2 %')
