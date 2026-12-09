%% runT1Sweeps  Parametric experiments on T1 (W2-D step 1): single-parameter sweeps, (phi, k) maps, solve-time statistics.
if batchStartupOptionUsed, set(0,'DefaultFigureVisible','off'); end
setupPaths;
[ops, T, free, prm, sha] = beamio.prodOps();
Rg = beamio.paramRanges(prm);
muBar = [0.7 0.01265 100 0.5];
pnames = {'r', '\phi', 'k', 'a'}; qn = {'w_{max}', 'M(0)', 'max|M|', 'max|V|', 'max foundation reaction', 'strain energy'};
qidx = [1 3 4 5 6 7];
nP = 41;
grids = {linspace(Rg(1, 1), Rg(1, 2), nP), logspace(log10(Rg(2, 1)), log10(Rg(2, 2)), nP), ...
         logspace(log10(Rg(3, 1)), log10(Rg(3, 2)), nP), linspace(Rg(4, 1), Rg(4, 2), nP)};
Qs = zeros(4, nP, 7);
for j = 1:4
    MU = repmat(muBar, nP, 1); MU(:, j) = grids{j}(:);
    S = timo.solveSet(ops, T, free, MU);
    assert(all(S.conv == 1));
    Qs(j, :, :) = reshape(S.Qoi, 1, nP, 7);
end
f = figure('Position', [50 50 1400 1500]);
tl = tiledlayout(6, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for iq = 1:6
    for j = 1:4
        nexttile;
        y = squeeze(Qs(j, :, qidx(iq)));
        if j == 2 || j == 3, semilogx(grids{j}, y, 'LineWidth', 1.4); else, plot(grids{j}, y, 'LineWidth', 1.4); end
        if min(y) > 0 && max(y)/min(y) > 20, set(gca, 'YScale', 'log'); end
        grid on;
        if iq == 6, xlabel(pnames{j}); end
        if j == 1, ylabel(qn{iq}); end
    end
end
title(tl, sprintf('Single-parameter sweeps (others at r=%.2g, \\phi=%.4g, k=%.3g, a=%.2g)', muBar));
exportgraphics(f, fullfile(beamio.resultsDir(), 'T1_sweeps_single.png'), 'Resolution', 110); close(f);
fprintf('single-parameter sweeps: 4 x %d solves, all converged\n', nP);
% span of each QoI over each parameter (max/min)
fprintf('| param | %s |\n|---|%s\n', strjoin(qn, ' | '), repmat('---|', 1, 6));
for j = 1:4
    fprintf('| %s | %s |\n', pnames{j}, strjoin(arrayfun(@(iq) sprintf('%.3g', max(Qs(j, :, qidx(iq)))/min(Qs(j, :, qidx(iq)))), 1:6, 'UniformOutput', false), ' | '));
end

%% two-parameter maps over (log phi, log k): r = 0.7, a = 0.5
nM = 41;
phis = logspace(log10(Rg(2, 1)), log10(Rg(2, 2)), nM); ks = logspace(log10(Rg(3, 1)), log10(Rg(3, 2)), nM);
Wmax = zeros(nM); Vmax = zeros(nM); W0 = zeros(1, nM);
for ik = 1:nM
    mu0 = [0.7 1e-6 ks(ik) 0.5];
    s0 = timo.solve(ops, timo.section(mu0), 'T1', T, free); q0 = timo.qoi(ops, s0); W0(ik) = q0(1);
    MU = [0.7*ones(nM, 1), phis(:), ks(ik)*ones(nM, 1), 0.5*ones(nM, 1)];
    S = timo.solveSet(ops, T, free, MU);
    assert(all(S.conv == 1));
    Wmax(:, ik) = S.Qoi(:, 1); Vmax(:, ik) = S.Qoi(:, 5);
end
ratio = Wmax./W0;      % rows: phi, cols: k
f = figure('Position', [50 50 1200 480]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for kind = 1:2
    nexttile;
    if kind == 1, Z = ratio; ttl = 'w_{max}(\phi) / w_{max}(\phi = 10^{-6})'; else, Z = log10(Vmax); ttl = 'log_{10} max|V|'; end
    imagesc(log10(phis), log10(ks), Z'); set(gca, 'YDir', 'normal'); colorbar; hold on;
    for c = [2 3 4]
        plot(log10(phis), c - log10(phis), 'w--', 'LineWidth', 1.2);
        text(log10(phis(end)) - 0.6, c - log10(phis(end)) + 0.15, sprintf('\\phi k = 10^%d', c), 'Color', 'w', 'FontSize', 8);
    end
    xlim(log10([phis(1) phis(end)])); ylim(log10([ks(1) ks(end)]));
    xlabel('log_{10} \phi'); ylabel('log_{10} k'); title(ttl);
end
title(tl, 'r = 0.7, a = 0.5');
exportgraphics(f, fullfile(beamio.resultsDir(), 'T1_sweeps_2d.png'), 'Resolution', 130); close(f);
fprintf('shear contribution ratio range: %.4f .. %.4f (1 = Euler-Bernoulli); max|V| range 10^%.2f .. 10^%.2f\n', min(ratio(:)), max(ratio(:)), log10(min(Vmax(:))), log10(max(Vmax(:))));
% ratio along the three phi*k = const lines (pairs with 1e-3 <= phi <= 0.16 and 10 <= k <= 1e5)
for c = [2 3 4]
    [PH, KK] = meshgrid(phis, ks); ok = abs(log10(PH.*KK) - c) < 0.05;
    fprintf('phi*k ~ 1e%d: ratio median %.3f (n=%d), max %.3f\n', c, median(ratio(ok')), nnz(ok), max(ratio(ok')));
end

%% single-solve timing (production mesh): 2000 random mu
MUt = beamio.sample(prm, 2000, prm.sampling.seed + 7007, 'random');
tAll = zeros(2000, 1); tSolve = tAll;
for i = 1:2000      % first iterations also warm up the JIT; all kept
    t = tic; sec = timo.section(MUt(i, :)); sol = timo.solve(ops, sec, 'T1', T, free); tSolve(i) = toc(t);
    t = tic; sec = timo.section(MUt(i, :)); sol = timo.solve(ops, sec, 'T1', T, free); timo.qoi(ops, sol); tAll(i) = toc(t);
end
tm = struct('solve_median_ms', 1e3*median(tSolve), 'solve_p95_ms', 1e3*prctile(tSolve, 95), 'solve_qoi_median_ms', 1e3*median(tAll), 'solve_qoi_p95_ms', 1e3*prctile(tAll, 95));
fprintf('single solve (assemble + solve): median %.3f ms, p95 %.3f ms; with QoI: median %.3f ms, p95 %.3f ms\n', tm.solve_median_ms, tm.solve_p95_ms, tm.solve_qoi_median_ms, tm.solve_qoi_p95_ms);
save(fullfile(beamio.resultsDir(), 'T1_sweeps.mat'), 'Qs', 'grids', 'muBar', 'ratio', 'Vmax', 'phis', 'ks', 'tm');
fid = fopen(fullfile(beamio.resultsDir(), 'timing_matlab.json'), 'w'); fwrite(fid, jsonencode(tm)); fclose(fid);
