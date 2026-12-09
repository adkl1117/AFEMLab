function pb = precond_basis(ops, mu_ref, T, free, cs)
%% timo.precond_basis  Foundation-aware reference basis (plan v3 8.3, scheme E).
%  Kbar = Kbar0 + kbar*Mbar on the free DOFs, Kbar = R'R (Cholesky),
%  R^-T Mbar R^-1 = U diag(nu) U',  Phi = R^-1 U  =>  Phi' Kbar Phi = I, Phi' Mbar Phi = diag(nu).
if nargin < 5, cs = 'T1'; end
sec = timo.section(mu_ref, cs);
fl = timo.fields(ops, sec);
[K, ~] = timo.assemble(ops, fl, 1);
M = blkdiag(ops.B0'*(ops.wq.*ops.B0), zeros(ops.nt));
Kb = T'*K*T; Mb = T'*M*T;
Kb = (Kb + Kb')/2; Mb = (Mb + Mb')/2;
Rc = chol(Kb);                       % upper, Kb = Rc'*Rc
S = Rc'\Mb/Rc; S = (S + S')/2;
[U, Nu] = eig(S);
[nu, ord] = sort(diag(Nu), 'descend'); U = U(:, ord);
Phi = Rc\U;
nu = max(nu, 0);   % tiny negative round-off values (~1e-19) clamped; Phi' Mbar Phi = diag(nu) holds to 1e-17
pb.Phi = Phi; pb.nu = nu(:); pb.kbar = mu_ref(3); pb.mu_ref = mu_ref(:)';
pb.Kbar0 = Kb - mu_ref(3)*Mb; pb.Mbar = Mb; pb.Kbar = Kb;
pb.orthK = norm(Phi'*Kb*Phi - eye(size(Phi, 1)), 'fro');
end
