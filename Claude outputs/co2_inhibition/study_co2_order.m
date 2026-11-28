function T = study_co2_order()
% CO2 inhibition sensitivity: G2 CO2 order -0.156 (HTC2), -0.36 (HTC1) and -0.6 (Bohlbro, as quoted by Ma and Lund 2003).
% Each order is re-anchored so the rate is unchanged at p_CO2 = 22 kPa, the top of the Hla 2009 fit range.
% Project base case (M7 membrane, 4.5 bar, register test feed). Not yet run by the author.
% Writes study_co2_order.csv next to this file.
if isempty(which('load_params')), setup_paths, end
p0 = load_params();

q_old  = p0.rate.G2.p_CO2.value;
q_list = [-0.156 -0.36 -0.6];
f_list = [1 0.3];                     % G2 rate scale: printed, and the working value from the Hla benchmark
T_list = [623.15 673.15 723.15];
walls  = {'isothermal', 'adiabatic'};
p_ref  = 22;                          % kPa

rows = [];
for f = f_list
    for T0 = T_list
        for w = 1:numel(walls)
            for q = q_list
                p = p0;
                p.rate.G2.p_CO2.value = q;
                p.rate.G2.log10_k0.value = p0.rate.G2.log10_k0.value + (q_old - q) * log10(p_ref) + log10(f);
                out = run_case(p, struct('T_in', T0, 'law', 'G2', 'wall', walls{w}));
                s = out.summary;
                pco2 = out.sol.F(:, 3) ./ sum(out.sol.F, 2) .* out.sol.P / 1e3;   % kPa along the bed
                rows = [rows; f, T0, w, q, s.X_CO, s.H2_recovery, s.T_out, max(pco2)]; %#ok<AGROW>
            end
        end
    end
end
T = array2table(rows, 'VariableNames', {'f', 'T_in_K', 'wall_1iso_2adi', 'CO2_order', 'X_CO', 'H2_recovery', 'T_out_K', 'max_pCO2_kPa'});
writetable(T, fullfile(fileparts(mfilename('fullpath')), 'study_co2_order.csv'));
disp(T)

% change relative to the HTC2 order, same f, temperature and wall
d = [];
for i = 1:3:height(T)
    base = T(i, :);
    for j = 1:2
        d = [d; T.f(i), T.T_in_K(i), T.wall_1iso_2adi(i), T.CO2_order(i + j), ...
             T.X_CO(i + j) - base.X_CO, T.H2_recovery(i + j) - base.H2_recovery]; %#ok<AGROW>
    end
end
D = array2table(d, 'VariableNames', {'f', 'T_in_K', 'wall_1iso_2adi', 'CO2_order', 'dX_CO', 'dH2_recovery'})
end
