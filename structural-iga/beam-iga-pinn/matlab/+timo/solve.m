function sol = solve(ops, sec, bckind, T, free)
%% timo.solve  Linear solve with embedded boundary conditions.
%  sol.P = all control points [P_w; P_theta].  T, free (optional) from timo.bc.
if nargin < 4, [T, free] = timo.bc(ops, bckind); end
fl = timo.fields(ops, sec);
[K, f] = timo.assemble(ops, fl, 1);
Kf = K(free, free);
Pf = Kf\f(free);
sol.P = T*Pf;
sol.Pfree = Pf;
sol.K = K; sol.f = f; sol.sec = sec;
sol.strainEnergy = 0.5*(sol.P'*K*sol.P);
sol.reaction = K*sol.P - f;
end
