% hla_table3_Tprofile.m  Hla 2015 Table 3 series, printed G2 (f = 1), plug flow with a prescribed gas temperature.
% Not yet run by the author. No heat balance: T falls linearly from 350 C to the Fig. 7 end value (read by eye).
% Fig. 7 gives only 4 and 8 L/min, and it is a shell-wall reading, so a +20 K case (gas warmer than the wall) is included.
% Measured X_CO (Fig. 6, by eye): 200 mm 5.8 / 3.1 (4 / 8 L/min); 450 mm 9.6 / 7.1; 780 mm 11.3 / 10.
setup_paths
p = load_params;

law   = 'G2';
flows = [4 8];
T_end = [249 299];                 % C at z = 780 mm, wall thermocouples with catalyst (Fig. 7)
dT    = [0 20];                    % K added to the whole profile
L_mm  = [200 450 780];
W_g   = [3.22 7.25 12.18];

Dm = 0.009525;  Ds = 0.0254;  eps = 0.40;  P = 16.01e5;
rho_p = pget(p, 'catalyst.Hla2015.rho_p');
A_bed = pi/4 * (Ds^2 - Dm^2);

rows = [];
for k = 1:numel(L_mm)
    L = L_mm(k) / 1000;
    rho_cat = W_g(k) * 1e-3 / (A_bed * L);               % kg catalyst per m3 of bed
    for j = 1:numel(flows)
        n_dry = flows(j) / 60 / 22.414;
        F_CO = 0.645 * n_dry;  F_H2 = 0.330 * n_dry;  F_CO2 = 0.025 * n_dry;
        F0 = [F_CO; 3 * (F_CO + F_CO2); F_CO2; F_H2; 0; 0];
        X = zeros(1, numel(dT));
        for m = 1:numel(dT)
            Tz = @(z) 273.15 + 350 + (T_end(j) - 350) * z / 0.78 + dT(m);
            rhs = @(z, F) [-1; -1; 1; 1; 0; 0] * rho_cat * A_bed * rate_wgs(p, law, Tz(z), P, F / sum(F), struct());
            [~, F] = ode15s(rhs, [0 L], F0);
            X(m) = 100 * (F0(1) - F(end, 1)) / F0(1);
        end
        rows = [rows; L_mm(k), flows(j), X];
    end
end
T = array2table(rows, 'VariableNames', {'L_mm', 'flow_Lmin', 'X_dT0', 'X_dT20'})
