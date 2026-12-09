function [E, Es] = energy(ops, P, sec)
%% timo.energy  Total potential energy, pointwise form identical to the torch version
%  (plan v3 8.2): dens = e th'^2/2 + a/(2 phi)(w'-th)^2 + k w^2/2 - q w;  E = sum wq*dens.
%  Es = strain energy (without the load term).
f = timo.fields(ops, sec);
Pw = P(1:ops.nw); Pt = P(ops.nw + 1:end);
w = ops.B0*Pw; dw = ops.B1*Pw; th = ops.C0*Pt; dth = ops.C1*Pt;
se = 0.5*f.e.*dth.^2 + 0.5*f.a/f.phi.*(dw - th).^2 + 0.5*f.k*w.^2;
E = sum(ops.wq.*(se - f.q.*w));
Es = sum(ops.wq.*se);
end
