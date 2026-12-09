function test_elem()
%% test_elem  Element-wise solver (adapted from solveStraightTimoshenkoBeam.m) versus the earlier global-operator assembly.
setupPaths; R = {};
for cs = {'T1', 'T2'}
    c = cs{1}; [ops, T, free, prm] = beamio.prodOps(c); g = ops.grid;
    B0 = zeros(g.G, g.nU); B1 = B0; C0 = zeros(g.G, g.nR); C1 = C0;
    for i = 1:g.G, B0(i, g.iU(i, :)) = g.NU(i, :); B1(i, g.iU(i, :)) = g.NUx(i, :); C0(i, g.iR(i, :)) = g.NR(i, :); C1(i, g.iR(i, :)) = g.NRx(i, :); end
    R = util.addCheck(R, [c ' grid: Gauss-point basis matrices == iga.operators (B0,B1,C0,C1), relative Frobenius (geometry Jacobian from the control points, as in the 3D code)'], max([norm(B0 - ops.B0, 'fro')/norm(ops.B0, 'fro'), norm(B1 - ops.B1, 'fro')/norm(ops.B1, 'fro'), norm(C0 - ops.C0, 'fro')/norm(ops.C0, 'fro'), norm(C1 - ops.C1, 'fro')/norm(ops.C1, 'fro')]), 1e-10);
    R = util.addCheck(R, [c ' grid: weights and points == iga.operators'], max(max(abs(g.w - ops.wq)), max(abs(g.xg - ops.xi_g))), 1e-13);
    mu = [0.6 0.02 3e3 0.45]; sec = timo.section(mu, c); fl = timo.fields(ops, sec);
    chi = double(rand(numel(ops.wq), 1) > 0.5);
    setenv('AFEM_SOLVER', 'legacy'); [K0, f0] = timo.assemble(ops, fl, chi); setenv('AFEM_SOLVER', '');
    [K1, f1] = timo.assemble(ops, fl, chi);
    R = util.addCheck(R, [c ' assemble: element-wise vs legacy K (rel. Frobenius) and f'], max(norm(K0 - K1, 'fro')/norm(K0, 'fro'), norm(f0 - f1)/norm(f0)), 1e-12);
end
[ops, ~, ~, ~] = beamio.prodOps('T2'); os = timo.prepT2(ops); sec = timo.section([0.7 0.01265 1e4 0.5], 'T2');
setenv('AFEM_SOLVER', 'legacy'); s0 = timo.solveT2(os, sec); setenv('AFEM_SOLVER', ''); s1 = timo.solveT2(os, sec);
R = util.addCheck(R, 'T2 active set: element-wise vs legacy solution (max rel.), same chi', max(abs(s0.P - s1.P))/max(abs(s0.P)) + double(~isequal(s0.chi, s1.chi)), 1e-10);
util.printChecks(R, 'test_elem');
end
