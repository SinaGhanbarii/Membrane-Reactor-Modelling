function [T, S] = study_claimB_box(opts)
% Claim B support (B2 note): outputs over the parameter box, and whether the model's answer is robust inside it.
%   Box (B2 note section 5): G2 rate scale 0.2-0.4, wall adiabatic to cooled U 0.5-4 W m-2 K-1 (T_wall 293.15 K),
%   membrane permeance x 0.03 to x 3 (perm_scale). Conditions on top of the box: inlet T, permeate pressure,
%   total feed, catalyst weight fraction (the catalyst-per-flow axis).
%   Per run: X_CO, X_eq (no-membrane equilibrium at the outlet T), H2 recovery, peak and outlet T, at_eq (X_CO within 2 % of
%   X_eq: the bed ends at no-membrane equilibrium, so the rate law cannot matter) and above_eq (X_CO more than 2 % above X_eq:
%   the membrane has shifted the equilibrium; the rate law can still matter or not, check the spread).
%   S: spread (max - min) of X_CO, recovery and peak T for every condition (mode, feed, inlet T, permeate pressure, catalyst
%   fraction), with a robust flag against the PLACEHOLDER tolerances tau = [0.05 0.05 25 K] (illustrative, mine; tolerances
%   must come from rig uncertainty). S is computed over the full box (scope 'full'), over rate scale x permeance with an
%   adiabatic wall ('adiabatic_rate_perm') and over the rate scale alone with an adiabatic wall and permeance x 1 ('adiabatic_rate').
% Usage:   T = study_claimB_box(struct('quick', true));          % 4 runs
%          [T, S] = study_claimB_box();                          % full box, vacuum and atmospheric, about 1800 runs
%          [T, S] = study_claimB_box(struct('thermal', {{'off', 'equil_co', 'equil_ct'}}));   % adds permeate thermal coupling (B6a)
% Writes results/claimB_box/study_claimB_box.csv and study_claimB_spread.csv at the repository root (results/ is git-ignored).
if nargin < 1, opts = struct(); end
quick = isfield(opts, 'quick') && opts.quick;
thermal = {'off'};  if isfield(opts, 'thermal'), thermal = opts.thermal; end
if isempty(which('load_params')), setup_paths, end
p0 = load_params();
root = fileparts(fileparts(which('setup_paths')));
sp = pbmr_const().species;
F0 = zeros(6, 1);
for i = 1:6, F0(i) = 1e-3 * pget(p0, ['cases.target.test_feed_mmol_s.' sp{i}]); end
P_in = pget(p0, 'cases.base.P_ret');
Pvac = pget(p0, 'cases.vacuum.P_perm');            % assumed vacuum pressure (A9); atmospheric base is cases.target.P_perm
Patm = pget(p0, 'cases.target.P_perm');

fs = [0.2 0.3 0.4];
walls = {'adiabatic', 0; 'cooled', 0.5; 'cooled', 1; 'cooled', 2; 'cooled', 4};
pss = [0.03 0.1 0.3 1 3];
T_ins = [623.15 673.15 723.15];
Pps = [Pvac Patm];
feeds = [1 4];                                      % multiples of the register test feed (2.2 mmol/s)
wcs = [0.095 0.19];
T_wall = 293.15;
if quick
    fs = 0.3;  walls = walls([1 4], :);  pss = [0.3 1];  T_ins = 673.15;  Pps = Pvac;  feeds = 1;  wcs = 0.095;  thermal = thermal(1);
end

tmpl = struct('mode', '', 'feed_mmol_s', NaN, 'T_in_K', NaN, 'P_perm_bar', NaN, 'w_cat', NaN, 'f', NaN, 'wall', '', 'U', NaN, 'perm_scale', NaN, ...
              'X_CO', NaN, 'X_eq', NaN, 'at_eq', false, 'above_eq', false, 'H2_recovery', NaN, 'T_max_C', NaN, 'T_out_C', NaN, ...
              'over450', false, 'n_flags', NaN, 'atom_error', NaN, 'error', "");
rows = tmpl([]);
n_tot = numel(thermal) * numel(feeds) * numel(T_ins) * numel(Pps) * numel(wcs) * numel(fs) * size(walls, 1) * numel(pss);
n = 0;  tic
for m = 1:numel(thermal)
for fd = feeds
for T0 = T_ins
for Pp = Pps
for wc = wcs
for f = fs
for w = 1:size(walls, 1)
for ps = pss
    n = n + 1;
    r = tmpl;  r.mode = thermal{m};  r.feed_mmol_s = 1e3 * fd * sum(F0);  r.T_in_K = T0;  r.P_perm_bar = Pp / 1e5;  r.w_cat = wc;
    r.f = f;  r.wall = walls{w, 1};  r.U = walls{w, 2};  r.perm_scale = ps;
    try
        p = p0;
        p.rate.G2.log10_k0.value = p0.rate.G2.log10_k0.value + log10(f);
        ov = struct('F_in', fd * F0, 'T_in', T0, 'P_in', P_in, 'P_perm', Pp, 'law', 'G2', 'wall', walls{w, 1}, 'perm_scale', ps, 'w_cat', wc);
        if strcmp(walls{w, 1}, 'cooled'), ov.U = walls{w, 2};  ov.T_wall = T_wall; end
        switch thermal{m}
            case 'equil_co', ov.perm_thermal = 'equil';
            case 'equil_ct', ov.perm_thermal = 'equil';  ov.flow = 'counter';
        end
        out = run_case(p, ov);
        s = out.summary;
        r.X_CO = s.X_CO;  r.X_eq = s.X_eq;  r.at_eq = abs(s.X_CO - s.X_eq) <= 0.02 * s.X_eq;  r.above_eq = s.X_CO > 1.02 * s.X_eq;  r.H2_recovery = s.H2_recovery;
        r.T_max_C = max(out.sol.T) - 273.15;  r.T_out_C = s.T_out - 273.15;  r.over450 = r.T_max_C > 450;
        r.n_flags = numel(s.flags);  r.atom_error = s.atom_error;
    catch err
        r.error = string(err.message);
    end
    rows(end + 1) = r; %#ok<AGROW>
    if mod(n, 100) == 0 || n == n_tot, fprintf('  %d / %d runs, %.0f s\n', n, n_tot, toc); end
end, end, end, end, end, end, end, end
T = struct2table(rows);
nerr = sum(strlength(T.error) > 0);
fprintf('%d runs, %d errors (an error is usually counter-current with no permeation to shoot for), %.0f s\n', height(T), nerr, toc);

ok = T(strlength(T.error) == 0, :);
fprintf('At no-membrane equilibrium (within 2 %%): %d of %d runs; above it (membrane gain): %d\n', sum(ok.at_eq), height(ok), sum(ok.above_eq));
for m = 1:numel(thermal)
    k = strcmp(ok.mode, thermal{m}) & ok.T_in_K >= 673 & strcmp(ok.wall, 'adiabatic');
    fprintf('  %-9s adiabatic, inlet >= 673 K: %d runs, %d at equilibrium, %d above; X_CO %.3f-%.3f, X_eq %.3f-%.3f\n', thermal{m}, sum(k), sum(ok.at_eq(k)), sum(ok.above_eq(k)), ...
            min(ok.X_CO(k)), max(ok.X_CO(k)), min(ok.X_eq(k)), max(ok.X_eq(k)));
end

% Spread over the box for every condition, for three nested scopes
tau = [0.05 0.05 25];
adi = strcmp(ok.wall, 'adiabatic');
S = [spread_table(ok, true(height(ok), 1), tau, 'full'); ...
     spread_table(ok, adi, tau, 'adiabatic_rate_perm'); ...
     spread_table(ok, adi & ok.perm_scale == 1, tau, 'adiabatic_rate')];
sc = unique(S.scope, 'stable');
for q = 1:numel(sc)
    k = strcmp(S.scope, sc{q});
    fprintf('Scope %-20s: %d of %d conditions robust (tau 0.05, 0.05, 25 K); median spread X_CO %.3f, recovery %.3f, peak T %.1f K\n', ...
            sc{q}, sum(S.robust(k)), sum(k), median(S.dX_CO(k)), median(S.dRecovery(k)), median(S.dTmax_K(k)));
end

if ~quick
    outdir = fullfile(root, 'results', 'claimB_box');
    if ~isfolder(outdir), mkdir(outdir); end
    writetable(T, fullfile(outdir, 'study_claimB_box.csv'));
    writetable(S, fullfile(outdir, 'study_claimB_spread.csv'));
    fprintf('Written to %s\n', outdir);
end
end

function S = spread_table(ok, mask, tau, scope)
% Spread (max - min) of X_CO, recovery and peak T over the runs selected by mask, per condition.
o = ok(mask, :);
if isempty(o), S = table(); return; end
[g, S] = findgroups(o(:, {'mode', 'feed_mmol_s', 'T_in_K', 'P_perm_bar', 'w_cat'}));
S.scope = repmat({scope}, height(S), 1);
S.n_runs = splitapply(@numel, o.X_CO, g);
S.dX_CO = splitapply(@(x) max(x) - min(x), o.X_CO, g);
S.dRecovery = splitapply(@(x) max(x) - min(x), o.H2_recovery, g);
S.dTmax_K = splitapply(@(x) max(x) - min(x), o.T_max_C, g);
S.frac_at_eq = splitapply(@mean, double(o.at_eq), g);
S.robust = S.dX_CO < tau(1) & S.dRecovery < tau(2) & S.dTmax_K < tau(3);
end
