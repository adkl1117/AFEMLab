%% runS1Matlab  S1 data and MATLAB-side independent check (W2-E step 4).
%  For 4 mu: MATLAB direct IGA solution P_s1; fminunc (quasi-newton, gradient supplied; and trust-region with
%  exact Hessian) on the energy of the free variables; errors vs the direct solution are printed.
if batchStartupOptionUsed, set(0,'DefaultFigureVisible','off'); end
setupPaths;
[ops, T, free, prm, sha] = beamio.prodOps();
MU_s1 = [0.7 0.01265 100 0.5; 0.4 0.16 1e5 1; 1.0 1e-3 10 0; 0.4 0.04 1e3 0.5];
n = ops.ndof; nf = numel(free);
P_s1 = zeros(4, n); P_qn = zeros(4, n); P_tr = zeros(4, n);
R = {};
for i = 1:4
    sec = timo.section(MU_s1(i, :));
    sol = timo.solve(ops, sec, 'T1', T, free); P_s1(i, :) = sol.P';
    s = 1/(185 + MU_s1(i, 3));       % amplitude scale as in the python variant 'raw'
    [K, f] = timo.assemble(ops, timo.fields(ops, sec), 1);
    Kf = K(free, free); ff = f(free);
    obj = @(v) deal(0.5*(s*v)'*Kf*(s*v) - ff'*(s*v), s*(Kf*(s*v) - ff));
    opt = optimoptions('fminunc', 'Algorithm', 'quasi-newton', 'SpecifyObjectiveGradient', true, 'MaxIterations', 5e4, ...
        'MaxFunctionEvaluations', 1e6, 'OptimalityTolerance', 1e-14, 'StepTolerance', 1e-20, 'Display', 'off');
    v = fminunc(obj, zeros(nf, 1), opt);
    P_qn(i, :) = (T*(s*v))';
    objH = @(v) deal(0.5*(s*v)'*Kf*(s*v) - ff'*(s*v), s*(Kf*(s*v) - ff), s^2*Kf);
    opt2 = optimoptions('fminunc', 'Algorithm', 'trust-region', 'SpecifyObjectiveGradient', true, 'HessianFcn', 'objective', 'SubproblemAlgorithm', 'factorization', ...
        'MaxIterations', 2000, 'OptimalityTolerance', 1e-14, 'StepTolerance', 1e-20, 'Display', 'off');
    v2 = fminunc(objH, zeros(nf, 1), opt2);
    P_tr(i, :) = (T*(s*v2))';
    e1 = norm(P_qn(i, :) - P_s1(i, :))/norm(P_s1(i, :)); e2 = norm(P_tr(i, :) - P_s1(i, :))/norm(P_s1(i, :));
    fprintf('S1 mu=%s: fminunc quasi-newton rel err %.2e, trust-region(Hessian) rel err %.2e\n', mat2str(MU_s1(i, :), 4), e1, e2);
    R = util.addCheck(R, sprintf('G1 MATLAB fminunc trust-region, mu %d', i), e2, 1e-8);
    R = util.addCheck(R, sprintf('(reported) fminunc quasi-newton, mu %d (tol 1e-8)', i), e1, 1e-8);
end
util.printChecks(R, 'S1 MATLAB-side fminunc');
meta = beamio.meta(prm, sha, 'runS1Matlab.m', ops, 'T1', struct('purpose', 'S1')); %#ok<NASGU>
save(fullfile(beamio.dataDir('v2'), 's1_T1.mat'), 'meta', 'MU_s1', 'P_s1', 'P_qn', 'P_tr', '-v7');
