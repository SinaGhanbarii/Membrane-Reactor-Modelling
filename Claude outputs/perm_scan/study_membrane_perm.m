function Res = study_membrane_perm()
% M7 overall permeance scale (x0.03 ... x3) at fixed n = 0.5, for two catalyst rate scales.
% Question: when does the membrane, not the reaction, limit X_CO and H2 recovery? Register feed only.
% Writes results/perm_scan/study_membrane_perm.csv (git ignores results/). Not yet run.
if isempty(which('load_params')), setup_paths, end
p0 = load_params();
root = fileparts(fileparts(fileparts(fileparts(which('load_params')))));   % repo root
sp = pbmr_const().species;
F0 = zeros(6, 1);
for i = 1:6, F0(i) = 1e-3 * pget(p0, ['cases.target.test_feed_mmol_s.' sp{i}]); end

perm_scales = [0.03 0.1 0.3 1 3];             % multiplies membrane.M7.Pm0 (n stays at the register value 0.5)
f_list = [0.3 1];                             % G2 rate scale (0.3 = benchmark-like, 1 = unscaled)
Tins = [623.15 673.15];
Pperms = [101325 20000];
flows = [1 4];                                % multiples of the register total flow (2.2 mmol/s)
walls = {'isothermal', 'adiabatic'};

nan = NaN;
tmpl = struct('perm_scale', nan, 'f_rate', nan, 'T_in_K', nan, 'P_perm_bar', nan, 'flow_mmol_s', nan, 'wall', '', ...
              'X_CO', nan, 'H2_recovery', nan, 'T_max_C', nan, 'T_out_C', nan, 'regime_dominant', '', 'error', "");
rows = tmpl([]);
tic
for f = f_list
    for ps = perm_scales
        for T0 = Tins
            for Pp = Pperms
                for fl = flows
                    for w = 1:numel(walls)
                        r = tmpl;  r.perm_scale = ps;  r.f_rate = f;  r.T_in_K = T0;  r.P_perm_bar = Pp / 1e5;
                        r.flow_mmol_s = 1e3 * sum(F0) * fl;  r.wall = walls{w};
                        try
                            p = p0;
                            p.rate.G2.log10_k0.value = p0.rate.G2.log10_k0.value + log10(f);
                            p.membrane.M7.Pm0.value = p0.membrane.M7.Pm0.value * ps;
                            out = run_case(p, struct('F_in', F0 * fl, 'T_in', T0, 'P_perm', Pp, 'law', 'G2', 'wall', walls{w}));
                            s = out.summary;
                            r.X_CO = s.X_CO;  r.H2_recovery = s.H2_recovery;
                            r.T_max_C = max(out.sol.T) - 273.15;  r.T_out_C = s.T_out - 273.15;
                            [~, imax] = max(s.regime_fraction);
                            r.regime_dominant = s.regime_names{imax};
                        catch err
                            r.error = string(err.message);
                        end
                        rows(end + 1) = r; %#ok<AGROW>
                        fprintf('%3d  f=%.1f perm x%.2g  T_in=%.0f K  P_perm=%.2f bar  %.1f mmol/s  %-10s  X_CO=%.3f  recovery=%.3f  Tmax=%.0f C  %s  %s\n', ...
                                numel(rows), r.f_rate, r.perm_scale, r.T_in_K, r.P_perm_bar, r.flow_mmol_s, r.wall, r.X_CO, r.H2_recovery, r.T_max_C, r.regime_dominant, r.error);
                    end
                end
            end
        end
    end
end
fprintf('%d runs in %.0f s\n', numel(rows), toc)

Res = struct2table(rows);
outdir = fullfile(root, 'results', 'perm_scan');
if ~isfolder(outdir), mkdir(outdir); end
writetable(Res, fullfile(outdir, 'study_membrane_perm.csv'));
end
