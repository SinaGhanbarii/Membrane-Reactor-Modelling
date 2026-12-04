function run_tests_perm_thermal()
%RUN_TESTS_PERM_THERMAL  Checks for the permeate thermal coupling (case field perm_thermal, task B6a/B6b).
%   Run:  >> clear functions; setup_paths; run_tests_perm_thermal
%   perm_thermal = 'equil' puts the permeate H2 stream at the bed temperature (no sweep). The reference effect sizes
%   come from an independent Python port (Cantera thermo, SciPy BDF), G2 rate law x 0.3, adiabatic wall, inlet 673.15 K,
%   permeate 0.2 bar, register test feed, M7 membrane, n = 0.5 (4 Dec 2026). Different thermodynamic data make the
%   absolute peak temperatures differ by a few K, so the tests compare the change caused by the coupling.
fprintf('=== pbmr1d MATLAB - permeate thermal coupling tests ===\n');
np = 0; nf = 0;
p = load_params();
k = pbmr_const();
pg = scale_g2(p, 0.3);
ov = struct('law', 'G2', 'wall', 'adiabatic', 'P_perm', 0.2e5, 'T_in', 673.15);

% 1. default and switch
c0 = make_case(p);
[np, nf] = check(np, nf, strcmp(c0.perm_thermal, 'off'), 'default perm_thermal is off');
ce = make_case(p, struct('perm_thermal', 'equil', 'flow', 'counter'));
[np, nf] = check(np, nf, strcmp(make_case(p, struct('flow', 'counter')).flow, 'cocurrent') && strcmp(ce.flow, 'counter'), ...
    'no sweep: flow is forced to cocurrent with perm_thermal off, kept with equil');
[np, nf] = check(np, nf, stops(@() make_case(p, struct('perm_thermal', 'maybe')), 'make_case:perm_thermal'), 'perm_thermal = maybe stops with make_case:perm_thermal');
[np, nf] = check(np, nf, stops(@() make_case(p, struct('perm_thermal', 'equil', 'sweep', 1e-3)), 'make_case:perm_thermal'), 'perm_thermal = equil with a sweep stops with make_case:perm_thermal');

% 2. off reproduces the base cases exactly (also covered by step 3 and run_verification)
a_off = run_case(p, struct('wall', 'adiabatic'));
a_def = run_case(p, struct('wall', 'adiabatic', 'perm_thermal', 'off'));
[np, nf] = check(np, nf, a_off.summary.X_CO == a_def.summary.X_CO && a_off.summary.T_out == a_def.summary.T_out, 'perm_thermal = off equals the default run');
[np, nf] = check(np, nf, relerr(a_off.summary.X_CO, 0.82940307) < 5e-4, sprintf('adiabatic base case unchanged: X_CO = 0.82940 (got %.5f)', a_off.summary.X_CO));

% 3. limits: no membrane or isothermal wall, equil changes nothing
for fl = {'cocurrent', 'counter'}
    nm_off = run_case(p, struct('perm_scale', 0, 'wall', 'adiabatic', 'flow', fl{1}, 'sweep', 0));
    nm_eq  = run_case(p, struct('perm_scale', 0, 'wall', 'adiabatic', 'flow', fl{1}, 'sweep', 0, 'perm_thermal', 'equil'));
    [np, nf] = check(np, nf, abs(nm_eq.summary.T_out - nm_off.summary.T_out) < 1e-9, sprintf('no membrane, %s: equil equals off (T_out)', fl{1}));
end
i_off = run_case(p, struct('wall', 'isothermal'));
i_eq  = run_case(p, struct('wall', 'isothermal', 'perm_thermal', 'equil'));
[np, nf] = check(np, nf, abs(i_eq.summary.X_CO - i_off.summary.X_CO) < 1e-12, 'isothermal wall: equil changes nothing');

% 4. effect of the coupling against the Python port (peak T change, X_CO and recovery change)
r0 = run_case(pg, ov).summary; s0 = run_case(pg, ov).sol;
rc = run_case(pg, setfield(ov, 'perm_thermal', 'equil')); %#ok<SFLD>
rn = run_case(pg, setfield(setfield(ov, 'perm_thermal', 'equil'), 'flow', 'counter')); %#ok<SFLD>
dT_co = max(rc.sol.T) - max(s0.T);
dT_ct = max(rn.sol.T) - max(s0.T);
[np, nf] = check(np, nf, abs(dT_co - (-17.2)) < 2, sprintf('co-current permeate: peak T falls by 17.2 K in the Python port (got %.1f K)', dT_co));
[np, nf] = check(np, nf, abs(dT_ct - 30.3) < 3, sprintf('counter-current permeate: peak T rises by 30.3 K in the Python port (got %.1f K)', dT_ct));
[np, nf] = check(np, nf, abs((rc.summary.X_CO - r0.X_CO) - 0.0037) < 0.003 && abs((rn.summary.X_CO - r0.X_CO) + 0.0070) < 0.003, ...
    sprintf('X_CO change +0.0037 (co) and -0.0070 (counter) in the Python port (got %+.4f, %+.4f)', rc.summary.X_CO - r0.X_CO, rn.summary.X_CO - r0.X_CO));
[np, nf] = check(np, nf, abs((rc.summary.H2_recovery - r0.H2_recovery) - 0.0021) < 0.003 && abs((rn.summary.H2_recovery - r0.H2_recovery) + 0.0039) < 0.003, ...
    sprintf('H2 recovery change +0.0021 (co) and -0.0039 (counter) in the Python port (got %+.4f, %+.4f)', rc.summary.H2_recovery - r0.H2_recovery, rn.summary.H2_recovery - r0.H2_recovery));

% 5. conservation: adiabatic wall, total enthalpy in = total enthalpy out (retentate + permeate H2 stream)
[~, h_in] = nasa_props(rc.case.T_in);
Hin = rc.case.F_in' * h_in;
ext = rc.case.F_in(1) - rc.sol.F(end, 1);
[~, h_L] = nasa_props(rc.sol.T(end));
Hout_co = rc.sol.F(end, :) * h_L + rc.sol.Fp(end) * h_L(k.idx.H2);          % permeate leaves at z = L at the bed temperature there
[np, nf] = check(np, nf, abs(Hout_co - Hin) < 1e-3 * abs(dH_wgs(rc.case.T_in) * ext), sprintf('co-current equil: enthalpy in = enthalpy out (difference %.2e W)', Hout_co - Hin));
[~, h_L] = nasa_props(rn.sol.T(end));  [~, h_0] = nasa_props(rn.sol.T(1));
Hout_ct = rn.sol.F(end, :) * h_L + rn.sol.Fp(1) * h_0(k.idx.H2);            % permeate leaves at z = 0 at the bed temperature there
[np, nf] = check(np, nf, abs(Hout_ct - Hin) < 1e-3 * abs(dH_wgs(rn.case.T_in) * (rn.case.F_in(1) - rn.sol.F(end, 1))), sprintf('counter-current equil: enthalpy in = enthalpy out (difference %.2e W)', Hout_ct - Hin));

% 6. element balance and permeate stream
[np, nf] = check(np, nf, rc.summary.atom_error < 1e-6 && rn.summary.atom_error < 1e-6, sprintf('equil: C, H, O, N balance closes (%.1e, %.1e)', rc.summary.atom_error, rn.summary.atom_error));
[np, nf] = check(np, nf, rn.sol.Fp(1) > 0 && abs(rn.sol.Fp(end)) < 1e-12, 'counter-current equil: permeate H2 leaves at z = 0 and is empty at z = L');

% 7. counter-current shooting robustness (4 Dec 2026): a strongly cooled bed with the counter-current coupling used to stop with
%    nasa_props:range, because the upper end of the shooting bracket (2 Gmax) cooled the bed under 300 K. Reference from the Python
%    port: G2 x 0.3, wall to 293.15 K with U = 4, inlet 623.15 K, permeate 0.2 bar, w_cat 0.095, register feed, permeance x 1:
%    X_CO 0.0276, H2 recovery 0.366, outlet 317 K.
ov7 = struct('law', 'G2', 'wall', 'cooled', 'U', 4, 'T_wall', 293.15, 'T_in', 623.15, 'P_perm', 0.2e5, 'w_cat', 0.095, ...
             'perm_thermal', 'equil', 'flow', 'counter');
r7 = [];
try
    r7 = run_case(pg, ov7);
catch err7
    fprintf('  (run_case stopped: %s)\n', err7.message);
end
[np, nf] = check(np, nf, ~isempty(r7), 'counter-current equil, cooled U = 4, 2.2 mmol/s, inlet 623 K: the run completes');
if ~isempty(r7)
    [np, nf] = check(np, nf, abs(r7.summary.X_CO - 0.0276) < 0.004 && abs(r7.summary.H2_recovery - 0.366) < 0.02 && abs(r7.summary.T_out - 317) < 6, ...
        sprintf('  matches the Python port: X_CO %.4f (0.0276), recovery %.3f (0.366), outlet %.1f K (317)', r7.summary.X_CO, r7.summary.H2_recovery, r7.summary.T_out));
    [np, nf] = check(np, nf, min(r7.sol.T) > 300 && r7.sol.Fp(1) > 0 && abs(r7.sol.Fp(end)) < 1e-12 && r7.summary.atom_error < 1e-6, ...
        '  bed stays above 300 K, permeate leaves at z = 0 and is empty at z = L, element balance closes');
end

% 8. no net permeation: the counter-current root is G0 = 0, not an error
nm0 = run_case(p, struct('perm_scale', 0, 'wall', 'adiabatic', 'flow', 'counter', 'sweep', 0, 'perm_thermal', 'equil'));
nm1 = [];
try
    nm1 = run_case(p, struct('perm_scale', 1e-16, 'wall', 'adiabatic', 'flow', 'counter', 'sweep', 0, 'perm_thermal', 'equil'));
catch err8
    fprintf('  (run_case stopped: %s)\n', err8.message);
end
[np, nf] = check(np, nf, ~isempty(nm1), 'counter-current equil with a negligible permeance (1e-16): the run completes (it used to stop with solve_countercurrent:bracket)');
if ~isempty(nm1)
    [np, nf] = check(np, nf, abs(nm1.summary.T_out - nm0.summary.T_out) < 1e-6 && abs(nm1.summary.X_CO - nm0.summary.X_CO) < 1e-9 && nm1.summary.H2_recovery < 1e-9, ...
        '  equals the bed without a membrane (T_out, X_CO), recovery about zero');
    [np, nf] = check(np, nf, any(contains(nm1.summary.flags, 'no net H2 permeation')), '  the run carries the flag "no net H2 permeation"');
end

fprintf('--- %d passed, %d failed ---\n', np, nf);
if nf == 0, fprintf('ALL PERMEATE THERMAL TESTS PASSED\n'); else, error('Permeate thermal tests failed'); end
end

function p2 = scale_g2(p, f)
% G2 rate law times f: add log10(f) to the log10 of the pre-exponential factor.
p2 = p;
v = p2.rate.G2.log10_k0;
if isstruct(v), p2.rate.G2.log10_k0.value = v.value + log10(f); else, p2.rate.G2.log10_k0 = v + log10(f); end
end

function [np, nf] = check(np, nf, ok, msg)
if ok, np = np + 1; fprintf('  PASS  %s\n', msg);
else,  nf = nf + 1; fprintf('  FAIL  %s\n', msg); end
end

function e = relerr(a, b), e = abs(a - b) ./ abs(b); end

function ok = stops(f, id)
ok = false;
try
    f();
catch err
    ok = strcmp(err.identifier, id);
end
end
