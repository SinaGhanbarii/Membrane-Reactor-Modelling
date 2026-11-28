% hla_scan_eta.m  Pore-diffusion switch on, printed G2 rate (f = 1), Hla 2015 runs 1a-3a, membrane off.
% Not yet run by the author. Scans D_eff and particle size; prints outlet X_CO and the eta along the bed.
% D_eff of about 1e-6 m2/s is Chinchen's value scaled to 16 bar (a different catalyst); 1e-8 is the extreme end.
setup_paths
p = load_params;

law    = 'G2';
U      = 2.1;
dp_mm  = [0.5 0.85];
Deffs  = [1e-6 3e-7 1e-7 3e-8 1e-8];
Tin_C  = [357 376 413];
W_cat  = 23.96e-3;
L = 0.54;  Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');
A_bed = pi/4 * (Ds^2 - Dm^2);
w_cat = W_cat / ((1 - eps) * rho_p * A_bed * L);

n_dry = 4 / 60 / 22.414;
F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
F_in = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];

rows = [];
for dp = dp_mm / 1000
    for De = Deffs
        for k = 1:3
            ov = struct('T_in', Tin_C(k) + 273.15, 'P_in', 16.01e5, 'F_in', F_in, 'L', L, 'D_m', Dm, 'D_s', Ds, ...
                        'eps', eps, 'w_cat', w_cat, 'law', law, 'wall', 'cooled', 'U', U, 'T_wall', 293.15, ...
                        'perm_scale', 0, 'eta', 'on', 'd_p', dp, 'D_eff', De);
            out = run_case(p, ov);
            rows = [rows; 1000 * dp, De, Tin_C(k), 100 * out.summary.X_CO, min(out.profile.eta), mean(out.profile.eta)];
        end
    end
end
T = array2table(rows, 'VariableNames', {'dp_mm', 'D_eff', 'Tin_C', 'X_CO', 'eta_min', 'eta_mean'})
disp('Measured X_CO: 25.5 / 87.4 / 92.2 %. Printed G2 with eta = 1 gives about 92 / 91 / 90 % (all ignited).')
