function genChecks(cs)
%% genChecks  S0 data: 10 random (P, mu); energy E, residual R (pointwise form), tangent K.
%  T1: P ~ 1e-2 randn.  T2 (W3-B item 6): P = true solution + random perturbation, rejected until every Gauss point has
%  |w_g| > 1e-3 max|w_g| (avoids the Hessian discontinuity) and chi contains both 0 and 1; K_T = stiffness at the current chi.
if nargin < 1, cs = 'T1'; end
if batchStartupOptionUsed, set(0,'DefaultFigureVisible','off'); end
setupPaths;
[ops, ~, ~, prm, sha] = beamio.prodOps(cs);
n = ops.ndof; nc = 10;
MUchk = beamio.sample(prm, nc, prm.sampling.seed + 4004, 'lhs', [], cs);
rng(prm.sampling.seed + 5005);
Echk = zeros(nc, 1); Rchk = zeros(nc, n); Kchk = zeros(nc*n, n); Pchk = zeros(nc, n); chichk = zeros(nc, numel(ops.wq));
if strcmp(cs, 'T2'), opsS = timo.prepT2(ops); else, rng(prm.sampling.seed + 5005); P1 = 1e-2*randn(nc, n); end
for i = 1:nc
    if strcmp(cs, 'T1')
        Pchk(i, :) = P1(i, :);
        sec = timo.section(MUchk(i, :));
        Echk(i) = timo.energy(ops, Pchk(i, :)', sec);
        Rchk(i, :) = timo.residual(ops, Pchk(i, :)', sec)';
        [K, f] = timo.assemble(ops, timo.fields(ops, sec), 1);
        e1 = norm(K*Pchk(i, :)' - f - Rchk(i, :)')/norm(Rchk(i, :)');
        e2 = abs(0.5*Pchk(i, :)*K*Pchk(i, :)' - f'*Pchk(i, :)' - Echk(i))/abs(Echk(i));
    else
        sec = timo.section(MUchk(i, :), 'T2'); sol = timo.solveT2(opsS, sec);
        wmax = max(abs(ops.B0*sol.P(1:ops.nw))); ok = false; tries = 0;
        while ~ok
            tries = tries + 1;
            d = randn(n, 1); d = d/norm(d)*(0.05 + 0.2*rand)*norm(sol.P);
            Pt = sol.P + d; wg = ops.B0*Pt(1:ops.nw);
            ok = min(abs(wg)) > 1e-3*max(abs(wg)) && any(wg > 0) && any(wg < 0);
            if tries > 20000, error('no admissible perturbation for sample %d', i); end
        end
        Pchk(i, :) = Pt'; [Echk(i), ~, Rc, chi] = timo.energyT2(ops, Pt, sec); Rchk(i, :) = Rc'; chichk(i, :) = chi';
        [K, f] = timo.assemble(ops, timo.fields(ops, sec), chi);
        e1 = norm(K*Pt - f - Rc)/norm(Rc);
        e2 = abs(0.5*Pt'*K*Pt - f'*Pt - Echk(i))/abs(Echk(i));   % k<w>_+^2 = k chi w^2 at the Gauss points
        fprintf('   sample %2d: tries %d, chi sum %d/%d\n', i, tries, sum(chi), numel(chi));
    end
    Kchk((i - 1)*n + (1:n), :) = K;
    fprintf('sample %2d: |R_pointwise - (KP - f)| %.1e, |E_pointwise - E_matrix| %.1e\n', i, e1, e2);
end
meta = beamio.meta(prm, sha, 'genChecks.m', ops, cs, struct('n_check', nc, 'K_layout', 'stacked: block i = rows (i-1)*n+1 : i*n')); %#ok<NASGU>
fn = fullfile(beamio.dataDir('v2'), sprintf('check_%s.mat', cs));
save(fn, 'meta', 'Pchk', 'MUchk', 'Echk', 'Rchk', 'Kchk', '-v7');
if strcmp(cs, 'T2'), save(fn, 'chichk', '-append'); end
fprintf('wrote %s\n', fn);
end
