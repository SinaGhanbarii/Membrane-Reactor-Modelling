function sol = solve_countercurrent(p, c)
% Counter-current with a sweep gas. The permeate stream leaves at z = 0 and is empty of H2 at z = L,
% so the H2 flow G0 in the permeate stream at z = 0 is found by shooting until G(L) = 0.
if c.perm_scale == 0
    sol = integrate_bed(p, c, 0);        % nothing permeates, so the permeate stream stays empty and there is nothing to shoot for
    if numel(sol.z) < 201
        error('solve_countercurrent:stopped', 'Integration stopped at z = %.4g m of %.4g m.', sol.z(end), c.L);
    end
    return
end
Gmax = c.F_in(4) + c.F_in(1);
miss = @(G0) endpoint(p, c, G0);
lo = 1e-12 * Gmax;
% The root is at most Gmax (all the feed H2 plus all the CO that can shift), so G(L) > 0 for every G0 above Gmax and a small
% margin keeps the sign change when recovery is almost 100 %. Keep the upper end close to Gmax: with the permeate heat coupling
% the bed's heat capacity flow is F cp - G cp_H2, and a G0 of 2 Gmax drives a cooled bed far below its solution, to the wall
% temperature and under the 300 K limit of the N2 data (nasa_props:range), although the converged solution stays above it.
hi = 1.01 * Gmax;
if miss(lo) > 0
    % Less than lo permeates over the whole bed (no H2 can cross, or a negligible amount), so the root is G0 = 0: the permeate
    % stream stays empty and the bed is the bed without permeation. This is the solution, not a failure.
    sol = integrate_bed(p, c, 0);
    if numel(sol.z) < 201
        error('solve_countercurrent:stopped', 'Integration stopped at z = %.4g m of %.4g m.', sol.z(end), c.L);
    end
    sol.no_permeation = true;
    return
end
if miss(hi) < 0
    error('solve_countercurrent:bracket', ['No sign change in G(L) between %.3g and %.3g mol/s. ' ...
          'Check that H2 can permeate (membrane, pressures, backperm).'], lo, hi);
end
G0 = fzero(miss, [lo, hi], optimset('TolX', 1e-15));
sol = integrate_bed(p, c, G0);
if numel(sol.z) < 201
    error('solve_countercurrent:stopped', 'Integration stopped at z = %.4g m of %.4g m.', sol.z(end), c.L);
end
end

function g = endpoint(p, c, G0)
s = integrate_bed(p, c, G0);
if numel(s.z) < 201
    error('solve_countercurrent:stopped', 'Integration stopped at z = %.4g m of %.4g m (G0 = %.3g mol/s).', s.z(end), c.L, G0);
end
g = s.Fp(end);
end
