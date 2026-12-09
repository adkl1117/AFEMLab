function S = solveSetT2(ops, MU, opt)
%% timo.solveSetT2  Solve T2 for each row of MU (active set).  Outputs P, P_bil, chi (N x G), Qoi (N x 12), conv, iters, time_s.
if nargin < 3, opt = struct(); end
ops = timo.prepT2(ops);
N = size(MU, 1); G = numel(ops.wq);
S.P = zeros(N, ops.ndof); S.P_bil = S.P; S.chi = zeros(N, G); S.Qoi = zeros(N, 12); S.conv = zeros(N, 1);
S.iters = zeros(N, 1); S.time_s = zeros(N, 1); S.relres = zeros(N, 1);
for i = 1:N
    t = tic;
    sec = timo.section(MU(i, :), 'T2');
    sol = timo.solveT2(ops, sec, opt);
    q = timo.qoiT2(ops, sol);
    S.time_s(i) = toc(t);
    S.P(i, :) = sol.P'; S.P_bil(i, :) = sol.P_bil'; S.chi(i, :) = sol.chi'; S.Qoi(i, :) = q; S.iters(i) = sol.iters;
    S.relres(i) = norm(sol.K*sol.P - sol.f, inf)/norm(sol.f, inf);
    S.conv(i) = sol.conv && all(isfinite(q)) && S.relres(i) < 1e-6;
end
end
