% hla_table3_fitf.m  Rate scale f that fits the Hla 2015 Table 3 series, plug flow with a prescribed gas temperature.
% Not yet run by the author. Measured values are read by eye from Fig. 6 (4 and 8 L/min only, as in Fig. 7).
setup_paths
p = load_params;

law   = 'G2';
fs    = 0.15:0.05:0.80;
flows = [4 8];
T_end = [249 299];                 % C at z = 780 mm (Fig. 7, wall thermocouples)
dT    = [0 20];                    % K added to the whole profile
L_mm  = [200 450 780];
W_g   = [3.22 7.25 12.18];
X_meas = [5.8 3.1; 9.6 7.1; 11.3 10.0];   % rows: 200, 450, 780 mm; columns: 4, 8 L/min

Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;  P = 16.01e5;
A_bed = pi/4 * (Ds^2 - Dm^2);

best = zeros(numel(dT), 1);
for m = 1:numel(dT)
    err = zeros(size(fs));
    for i = 1:numel(fs)
        for k = 1:numel(L_mm)
            L = L_mm(k) / 1000;
            rho_cat = fs(i) * W_g(k) * 1e-3 / (A_bed * L);
            for j = 1:numel(flows)
                n_dry = flows(j) / 60 / 22.414;
                F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
                F0 = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];
                Tz = @(z) 273.15 + 350 + (T_end(j) - 350) * z / 0.78 + dT(m);
                rhs = @(z, F) [-1; -1; 1; 1; 0; 0] * rho_cat * A_bed * rate_wgs(p, law, Tz(z), P, F / sum(F), struct());
                [~, F] = ode15s(rhs, [0 L], F0);
                X = 100 * (F0(1) - F(end, 1)) / F0(1);
                err(i) = err(i) + (X - X_meas(k, j))^2;
            end
        end
    end
    [~, ib] = min(err);
    best(m) = fs(ib);
    fprintf('dT = %2d K: best f = %.2f, RMS error = %.2f %% X_CO\n', dT(m), fs(ib), sqrt(err(ib) / 6));
end
