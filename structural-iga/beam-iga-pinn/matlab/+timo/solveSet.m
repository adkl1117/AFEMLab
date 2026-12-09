function S = solveSet(ops, T, free, MU)
%% timo.solveSet  Solve T1 for each row of MU.  S.P (N x n_dof), S.Qoi (N x 7), S.conv (N x 1),
%  S.time_s (N x 1, assemble + solve + QoI), S.iters = 0 (linear).  conv = 0 if non-finite or the relative
%  residual of the reduced system exceeds 1e-6 (the sample is kept, never dropped).
N = size(MU, 1);
S.P = zeros(N, ops.ndof); S.Qoi = zeros(N, 7); S.conv = zeros(N, 1); S.time_s = zeros(N, 1); S.iters = zeros(N, 1);
S.relres = zeros(N, 1);
for i = 1:N
    t = tic;
    sec = timo.section(MU(i, :));
    sol = timo.solve(ops, sec, 'T1', T, free);
    q = timo.qoi(ops, sol);
    S.time_s(i) = toc(t);
    S.P(i, :) = sol.P';
    S.Qoi(i, :) = q;
    Kf = sol.K(free, free); ff = sol.f(free);
    S.relres(i) = norm(Kf*sol.Pfree - ff, inf)/norm(ff, inf);
    S.conv(i) = all(isfinite(q)) && all(isfinite(sol.P)) && S.relres(i) < 1e-6;
end
end
