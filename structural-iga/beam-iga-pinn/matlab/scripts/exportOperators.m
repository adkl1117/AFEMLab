function exportOperators(cs)
%% exportOperators  Write data/v2/operators_<cs>_<tag>.mat (plan v3 3.3 / task W2-D step 2, W3-B item 2).
%  T1: operators_T1_p5_grad40_ng6.mat   T2: operators_T2_p5_uni<n>_ng8.mat
%  T2 has no constraint: T_T2 = identity, free_T2_idx1 = all dof; the foundation-aware basis uses K_bar = K(bilateral, mu_ref) + 0,
%  K_bar0 is singular (rigid modes) but K_bar = K_bar0 + kbar*M_bar is SPD (Cholesky is checked).
if nargin < 1, cs = 'T1'; end
if batchStartupOptionUsed, set(0,'DefaultFigureVisible','off'); end
setupPaths;
[ops, T, free, prm, sha] = beamio.prodOps(cs);
mu_ref = prm.iga_pinn.mu_ref.(cs)(:)';
pb = timo.precond_basis(ops, mu_ref, T, free, cs);
fprintf('Phi: K-orthogonality defect %.2e, nu range [%.3e, %.3e]\n', pb.orthK, min(pb.nu), max(pb.nu));
fprintf('Phi^T Mbar Phi - diag(nu): %.2e; cond-free Cholesky of Kbar ok\n', norm(pb.Phi'*pb.Mbar*pb.Phi - diag(pb.nu), 'fro'));
if strcmp(cs, 'T2')
    ev = eig(pb.Kbar0); fprintf('T2 Kbar0 smallest eigenvalues (rigid modes expected ~0): %s\n', mat2str(sort(ev(1:3))', 3));
    tag = sprintf('p%d_uni%d_ng%d', ops.p, ops.nel, ops.ng);
else
    tag = sprintf('p%d_grad%d_ng%d', ops.p, ops.nel, ops.ng);
end
meta = beamio.meta(prm, sha, 'exportOperators.m', ops, cs, struct('mesh', tag, 'n_w', ops.nw, 'n_theta', ops.nt, 'n_free', numel(free))); %#ok<NASGU>
xi_g = ops.xi_g; wq = ops.wq; B0 = ops.B0; B1 = ops.B1; B2 = ops.B2; C0 = ops.C0; C1 = ops.C1; %#ok<NASGU>
x_fine = ops.x_fine; Bx0 = ops.Bx0; Bx1 = ops.Bx1; Cx0 = ops.Cx0; Cx1 = ops.Cx1; %#ok<NASGU>
breaks = ops.breaks(:); knots_w = ops.knots_w(:); knots_t = ops.knots_t(:); %#ok<NASGU>
vars = struct();
vars.(['T_' cs]) = T; vars.(['free_' cs '_idx1']) = free(:);
vars.(['Phi_' cs]) = pb.Phi; vars.(['nu_' cs]) = pb.nu; vars.(['kbar_' cs]) = pb.kbar; vars.(['mu_ref_' cs]) = pb.mu_ref(:);
vars.(['Kbar0_' cs]) = pb.Kbar0; vars.(['Mbar_' cs]) = pb.Mbar;
file = fullfile(beamio.dataDir('v2'), ['operators_' cs '_' tag '.mat']);
save(file, 'meta', 'xi_g', 'wq', 'B0', 'B1', 'B2', 'C0', 'C1', 'x_fine', 'Bx0', 'Bx1', 'Cx0', 'Cx1', 'breaks', 'knots_w', 'knots_t', '-v7');
save(file, '-struct', 'vars', '-append');
fprintf('wrote %s  (params_sha %s)\n', file, sha);
end
