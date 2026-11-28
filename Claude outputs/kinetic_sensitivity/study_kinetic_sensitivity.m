function Res = study_kinetic_sensitivity()
% Kinetic sensitivity on the project base case (M7 membrane, 4.5 bar, register feed). Not yet run by the author.
%   S: rate-law scale (K1 x1, x0.3, x0.07; G2 x1, x0.5, x0.25) x inlet temperature x wall (isothermal, adiabatic)
%   P: K1 ln k0 +-1 and E +-709 K x R, each alone, at K1 scale x1 and x0.07, at 623 K and 673 K, both walls
% Writes study_kinetic_sensitivity.csv next to this file (not in the repository).
if isempty(which('load_params')), setup_paths, end
p0 = load_params();
R = pbmr_const().R;
Tin = 573.15:25:723.15;                       % 300 to 450 C
walls = {'isothermal', 'adiabatic'};

cases = struct('part', {}, 'law', {}, 'f', {}, 'pert', {}, 'T_in', {}, 'wall', {});
for law = {'K1', 'G2'}
    fs = [1 0.3 0.07];
    if strcmp(law{1}, 'G2'), fs = [1 0.5 0.25]; end
    for f = fs
        for T0 = Tin
            for w = walls
                cases(end + 1) = struct('part', 'S', 'law', law{1}, 'f', f, 'pert', 'none', 'T_in', T0, 'wall', w{1}); %#ok<AGROW>
            end
        end
    end
end
for f = [1 0.07]
    for pert = {'lnk0_plus', 'lnk0_minus', 'E_plus', 'E_minus'}
        for T0 = [623.15 673.15]
            for w = walls
                cases(end + 1) = struct('part', 'P', 'law', 'K1', 'f', f, 'pert', pert{1}, 'T_in', T0, 'wall', w{1}); %#ok<AGROW>
            end
        end
    end
end

nan = NaN;
tmpl = struct('part', '', 'law', '', 'f', nan, 'pert', '', 'T_K', nan, 'wall', '', 'X_CO', nan, 'X_eq', nan, ...
              'H2_recovery', nan, 'T_max', nan, 'T_out', nan, 'regime_dominant', '', ...
              'f_noflux', nan, 'f_reaction', nan, 'f_pinch', nan, 'f_permeance', nan, 'f_idle', nan, 'error', "");
rows = tmpl([]);
for i = 1:numel(cases)
    c = cases(i);
    r = tmpl;  r.part = c.part;  r.law = c.law;  r.f = c.f;  r.pert = c.pert;  r.T_K = c.T_in;  r.wall = c.wall;
    try
        p = apply_case(p0, c, R);
        out = run_case(p, struct('T_in', c.T_in, 'law', c.law, 'wall', c.wall));
        s = out.summary;
        r.X_CO = s.X_CO;  r.X_eq = s.X_eq;  r.H2_recovery = s.H2_recovery;
        r.T_max = max(out.sol.T);  r.T_out = s.T_out;
        fr = s.regime_fraction;
        r.f_noflux = fr(1);  r.f_reaction = fr(2);  r.f_pinch = fr(3);  r.f_permeance = fr(4);  r.f_idle = fr(5);
        [~, imax] = max(fr);
        r.regime_dominant = s.regime_names{imax};
    catch err
        r.error = string(err.message);
    end
    rows(end + 1) = r; %#ok<AGROW>
    fprintf('%3d/%d  %s  %s x%g %s  T=%.0f  %s  X_CO=%.4f\n', i, numel(cases), r.part, r.law, r.f, r.pert, r.T_K, r.wall, r.X_CO);
end

Res = struct2table(rows);
writetable(Res, fullfile(fileparts(mfilename('fullpath')), 'study_kinetic_sensitivity.csv'));

S = Res(strcmp(Res.part, 'S') & Res.error == "", :);
wall = categorical(S.wall);
dom = categorical(S.regime_dominant);
[g, wallg, TK] = findgroups(wall, S.T_K);
nreg = splitapply(@(x) numel(unique(x)), dom, g);
flip = table(wallg, TK, nreg);
disp('Wall and inlet temperatures where the dominant regime differs between the six law/scale choices:')
disp(flip(flip.nreg > 1, :))
end

function p = apply_case(p, c, R)
switch c.law
    case 'K1', p.rate.K1.ln_k0.value = p.rate.K1.ln_k0.value + log(c.f);
    case 'G2', p.rate.G2.log10_k0.value = p.rate.G2.log10_k0.value + log10(c.f);
end
switch c.pert
    case 'lnk0_plus',  p.rate.K1.ln_k0.value = p.rate.K1.ln_k0.value + 1;
    case 'lnk0_minus', p.rate.K1.ln_k0.value = p.rate.K1.ln_k0.value - 1;
    case 'E_plus',     p.rate.K1.E.value = p.rate.K1.E.value + 709 * R;
    case 'E_minus',    p.rate.K1.E.value = p.rate.K1.E.value - 709 * R;
end
end
