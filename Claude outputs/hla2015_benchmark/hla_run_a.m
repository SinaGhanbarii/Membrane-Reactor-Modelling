% hla_run_a.m  Hla 2015 runs 1a-3a (membrane switched off) in the MATLAB model.
% Not yet run by the author. Put this file and hla2015_fig14_15_values.csv in one folder.
% In MATLAB:  cd to the repo's matlab folder, run  setup_paths , then add this folder to the path and run hla_run_a.
setup_paths
p = load_params;

law   = 'G2';        % 'G2' or 'K1'
f     = 0.2;           % rate scale; 1 = printed rate law
U     = 2.1;         % W/m2/K, refit on the Table 2 inert runs first
W_cat = 23.96e-3;    % kg catalyst (Hla 2015, Section 4.4)

Tin_C  = [357 376 413];
X_meas = [25.5 87.4 92.2];

L = 0.54;  Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');
A_bed = pi/4 * (Ds^2 - Dm^2);
w_cat = f * W_cat / ((1 - eps) * rho_p * A_bed * L);   % rate is proportional to w_cat, so f scales the rate

n_dry = 4 / 60 / 22.414;                               % mol/s, 4 L/min dry gas at 0 C
F_CO  = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
F_in  = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0]; % CO, H2O, CO2, H2, CH4, N2 (steam:carbon 3)

d = readtable('hla2015_fig14_15_values.csv', 'CommentStyle', '#');
Tcol = {'T_C_Run3a_Tin357', 'T_C_Run2a_Tin376', 'T_C_Run1a_Tin413'};

X_model = zeros(1, 3);
figure; hold on
for k = 1:3
    ov = struct('T_in', Tin_C(k) + 273.15, 'P_in', 16.01e5, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, ...
                'eps', eps, 'w_cat', w_cat, 'law', law, 'wall', 'cooled', 'U', U, 'T_wall', 293.15, 'perm_scale', 0);
    out = run_case(p, ov);
    X_model(k) = 100 * out.summary.X_CO;
    h = plot(1000 * out.sol.z, out.sol.T - 273.15, '-');
    plot(d.z_mm, d.(Tcol{k}), 'o', 'Color', h.Color)
end
xlabel('z (mm)'), ylabel('gas temperature (C)'), title(sprintf('%s, f = %g, U = %g', law, f, U))

table(Tin_C', X_meas', X_model', 'VariableNames', {'Tin_C', 'X_CO_measured', 'X_CO_model'})
