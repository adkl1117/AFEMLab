function genDataset(cs)
%% genDataset  Datasets of case cs ('T1' default, 'T2'): train N = 20..500, val 50, test 200, extrap 50, ampfit 50 (seed 4004) -> data/v2.
%  T2 extra variables: P_bil, chi (N x G), contact_len (discrete), contact_len_fine, x_a, x_b, n_segments, iters, lift_max.
if nargin < 1, cs = 'T1'; end
if batchStartupOptionUsed, set(0,'DefaultFigureVisible','off'); end
setupPaths;
[ops, T, free, prm, sha] = beamio.prodOps(cs);
smp = prm.sampling; seed = smp.seed;
sets = {};
for N = smp.train_sizes(:)'
    sets(end + 1, :) = {sprintf('ds_%s_train_N%d_v2.mat', cs, N), beamio.sample(prm, N, seed + N, 'lhs', [], cs)}; %#ok<AGROW>
end
sets(end + 1, :) = {sprintf('ds_%s_val_v2.mat', cs), beamio.sample(prm, smp.val, seed + 1001, 'lhs', [], cs)};
sets(end + 1, :) = {sprintf('ds_%s_test_v2.mat', cs), beamio.sample(prm, smp.test, seed + 2002, 'lhs', [], cs)};
sets(end + 1, :) = {sprintf('ds_%s_extrap_v2.mat', cs), beamio.sample(prm, smp.extrap, seed + 3003, 'extrap', smp.extrap_margin, cs)};
sets(end + 1, :) = {sprintf('ds_%s_ampfit_v2.mat', cs), beamio.sample(prm, 50, seed + 4004, 'lhs', [], cs)};
if strcmp(cs, 'T2'), qn = timo.qoiNamesT2(); else, qn = timo.qoiNames(); end
qoi_names = jsonencode(qn); %#ok<NASGU>
R = {};
for i = 1:size(sets, 1)
    MU = sets{i, 2};
    if strcmp(cs, 'T2')
        S = timo.solveSetT2(ops, MU);
        P_bil = S.P_bil; chi = S.chi; contact_len = S.Qoi(:, 7); contact_len_fine = S.Qoi(:, 8); x_a = S.Qoi(:, 9); x_b = S.Qoi(:, 10); %#ok<NASGU>
        n_segments = S.Qoi(:, 11); lift_max = S.Qoi(:, 12); %#ok<NASGU>
    else
        S = timo.solveSet(ops, T, free, MU);
    end
    P = S.P; Qoi = S.Qoi; conv = S.conv; iters = S.iters; time_s = S.time_s; relres = S.relres; %#ok<NASGU>
    meta = beamio.meta(prm, sha, 'genDataset.m', ops, cs, struct('file', sets{i, 1}, 'N', size(MU, 1), 'seed', seed)); %#ok<NASGU>
    fn = fullfile(beamio.dataDir('v2'), sets{i, 1});
    save(fn, 'meta', 'MU', 'P', 'Qoi', 'qoi_names', 'conv', 'iters', 'time_s', 'relres', '-v7');
    if strcmp(cs, 'T2'), save(fn, 'P_bil', 'chi', 'contact_len', 'contact_len_fine', 'x_a', 'x_b', 'n_segments', 'lift_max', '-append'); end
    fprintf('%-28s N=%4d  conv=%d/%d  max relres %.1e  median time %.2f ms  max iters %d  params_sha %s\n', sets{i, 1}, size(MU, 1), sum(S.conv), numel(S.conv), max(S.relres), 1e3*median(S.time_s), max(S.iters), sha(1:12));
    R = util.addCheck(R, [sets{i, 1} ': samples with conv = 0'], sum(S.conv == 0), 0);
    R = util.addCheck(R, [sets{i, 1} ': non-finite values'], sum(~isfinite(P(:))) + sum(~isfinite(Qoi(:))), 0);
    if strcmp(cs, 'T2'), fprintf('   n_segments ~= 1: %d samples, contact reaching an end: %d, lift_max min %.1e\n', sum(S.Qoi(:, 11) ~= 1), sum(S.Qoi(:, 9) < 1e-3 | S.Qoi(:, 10) > 1 - 1e-3), min(S.Qoi(:, 12))); end
    U = beamio.muToUnit(prm, MU, cs);
    if contains(sets{i, 1}, 'extrap')
        R = util.addCheck(R, 'extrap: samples with no coordinate outside the training range', sum(~any(U < 0 | U > 1, 2)), 0);
        R = util.addCheck(R, 'extrap: max coordinate excursion (normalised) <= 0.15', max(max(max(-U, U - 1))), 0.15 + 1e-9);
    else
        R = util.addCheck(R, [sets{i, 1} ': samples outside the training range'], sum(any(U < -1e-12 | U > 1 + 1e-12, 2)), 0);
    end
end
Utrain = beamio.sample(prm, 500, seed + 500, 'lhs', [], cs); Utest = beamio.sample(prm, 200, seed + 2002, 'lhs', [], cs);
R = util.addCheck(R, 'test set shares no point with train N=500', double(any(ismember(Utrain, Utest, 'rows'))), 0);
util.printChecks(R, ['Dataset checks ' cs]);
end
