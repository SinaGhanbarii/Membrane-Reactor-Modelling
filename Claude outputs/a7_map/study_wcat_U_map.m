function Res = study_wcat_U_map(quick)
% A7 map: G2 rate scale x wall U x inlet temperature, on the register feed and on the H2SITE-type feed.
% Not yet run. Call study_wcat_U_map(true) first: 4 cases only.
% The H2SITE feed is read from params/rig_private.yaml and scaled to the register's total flow, so it
% is the composition and S/CO only, in the Hla-type geometry of the register base case.
% Output goes to results/a7_map, which git ignores.
if nargin < 1, quick = false; end
if isempty(which('load_params')), setup_paths, end
p0 = load_params();
root = fileparts(fileparts(fileparts(fileparts(which('load_params')))));   % repo root: load_params is in matlab/src/params
sp = pbmr_const().species;
F0 = zeros(6, 1);
for i = 1:6, F0(i) = 1e-3 * pget(p0, ['cases.target.test_feed_mmol_s.' sp{i}]); end

feeds = struct('name', 'register', 'F', F0, 'T_in', [623.15 673.15 723.15], ...
               'P_in', pget(p0, 'cases.base.P_ret'), 'P_perm', pget(p0, 'cases.target.P_perm'));
yml = fullfile(root, 'params', 'rig_private.yaml');
if isfile(yml)
    feeds(2) = manual_feed(fileread(yml), F0);
else
    disp('params/rig_private.yaml not found: running the register feed only.')
end

fs = [0.2 0.3 0.4];
walls = {'adiabatic', 0; 'cooled', 0.2; 'cooled', 0.5; 'cooled', 1; 'cooled', 2; 'cooled', 4};
if quick, fs = 0.3; walls = walls([1 3], :); end
T_wall = 293.15;
flows = [1 4];                                % multiples of the register total flow (2.2 mmol/s); 4 is about the Hla 4 L/min run
if quick, flows = 1; end

nan = NaN;
tmpl = struct('feed', '', 'f', nan, 'wall', '', 'U', nan, 'UA_over_Fcp', nan, 'T_in_K', nan, 'P_perm_bar', nan, 'flow_mmol_s', nan, ...
              'X_CO', nan, 'X_eq', nan, 'H2_recovery', nan, 'T_max_C', nan, 'z_peak_frac', nan, 'T_out_C', nan, ...
              'frac_below_325C', nan, 'over450', false, 'over470', false, 'regime_dominant', '', 'atom_error', nan, 'error', "");
rows = tmpl([]);
tic
for k = 1:numel(feeds)
    fd = feeds(k);
    Ts = fd.T_in;  Pps = fd.P_perm;
    if quick, Ts = Ts(1); Pps = Pps(1); end
    for T0 = Ts
        for Pp = Pps
            for fl = flows
            for f = fs
                for w = 1:size(walls, 1)
                    r = tmpl;  r.feed = fd.name;  r.f = f;  r.wall = walls{w, 1};  r.U = walls{w, 2};
                    r.T_in_K = T0;  r.P_perm_bar = Pp / 1e5;  r.flow_mmol_s = 1e3 * sum(fd.F) * fl;
                    try
                        p = p0;
                        p.rate.G2.log10_k0.value = p0.rate.G2.log10_k0.value + log10(f);
                        ov = struct('F_in', fd.F * fl, 'T_in', T0, 'P_in', fd.P_in, 'P_perm', Pp, 'law', 'G2', 'wall', walls{w, 1});
                        if strcmp(walls{w, 1}, 'cooled'), ov.U = walls{w, 2};  ov.T_wall = T_wall; end
                        out = run_case(p, ov);
                        r.UA_over_Fcp = walls{w, 2} * pi * out.case.D_s * out.case.L / ((fd.F * fl)' * nasa_props(T0));
                        s = out.summary;  T = out.sol.T;
                        [Tm, im] = max(T);
                        r.X_CO = s.X_CO;  r.X_eq = s.X_eq;  r.H2_recovery = s.H2_recovery;
                        r.T_max_C = Tm - 273.15;  r.z_peak_frac = out.sol.z(im) / out.case.L;  r.T_out_C = s.T_out - 273.15;
                        r.frac_below_325C = mean(T < 598.15);
                        r.over450 = Tm > 723.15;  r.over470 = Tm > 743.15;
                        r.atom_error = s.atom_error;
                        [~, imax] = max(s.regime_fraction);
                        r.regime_dominant = s.regime_names{imax};
                    catch err
                        r.error = string(err.message);
                    end
                    rows(end + 1) = r; %#ok<AGROW>
                    fprintf('%3d  %-8s %.1f mmol/s  f=%.1f %-9s U=%g  UA/Fcp=%.2f  T_in=%.0f K  P_perm=%.2f bar  Tmax=%.0f C  X_CO=%.3f  %s\n', ...
                            numel(rows), r.feed, r.flow_mmol_s, r.f, r.wall, r.U, r.UA_over_Fcp, r.T_in_K, r.P_perm_bar, r.T_max_C, r.X_CO, r.error);
                end
            end
            end
        end
    end
end
fprintf('%d runs in %.0f s\n', numel(rows), toc)

Res = struct2table(rows);
outdir = fullfile(root, 'results', 'a7_map');
if ~isfolder(outdir), mkdir(outdir); end
writetable(Res, fullfile(outdir, 'study_wcat_U_map.csv'));

ok = Res.error == "";
for k = 1:numel(feeds)
    m = ok & strcmp(Res.feed, feeds(k).name);
    fprintf('%s feed: %d runs, %d above 450 C, %d above 470 C, highest bed T %.0f C\n', ...
            feeds(k).name, sum(m), sum(Res.over450(m)), sum(Res.over470(m)), max(Res.T_max_C(m)));
end
end

function f = manual_feed(t, F0)
keys = {'CO', 'CO2', 'H2', 'CH4', 'N2'};
y = zeros(5, 1);
for i = 1:5, y(i) = first_num(t, ['(?m)^\s*' keys{i} ':\s*([-+0-9.eE]+)']) / 100; end
M = [28.010 44.009 2.016 16.043 28.013];
ns = first_num(t, 'syngas_mass_flow_kg_h:\s*([-+0-9.eE]+)') * 1000 / 3600 / (M * y);
nw = first_num(t, 'water_mass_flow_kg_h:\s*([-+0-9.eE]+)') * 1000 / 3600 / 18.015;
F = [y(1) * ns; nw; y(2) * ns; y(3) * ns; y(4) * ns; y(5) * ns];
F = F * sum(F0) / sum(F);
Tin = first_num(t, 'T_inlet_C:\s*([-+0-9.eE]+)') + 273.15;
Pret = first_array(t, 'P_ret_barg');
Pperm = first_array(t, 'P_perm_bara');
f = struct('name', 'manual', 'F', F, 'T_in', [Tin 623.15], 'P_in', (mean(Pret) + 1.01325) * 1e5, 'P_perm', Pperm * 1e5);
end

function v = first_num(t, pat)
tok = regexp(t, pat, 'tokens', 'once');
if isempty(tok), error('study_wcat_U_map:yaml', 'Pattern %s not found in rig_private.yaml.', pat), end
v = str2double(tok{1});
end

function v = first_array(t, key)
tok = regexp(t, [key ':\s*\[([^\]]*)\]'], 'tokens', 'once');
if isempty(tok), error('study_wcat_U_map:yaml', 'Key %s not found in rig_private.yaml.', key), end
v = str2double(strsplit(strtrim(tok{1}), ','));
end
