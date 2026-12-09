function [E, Es, R, chi] = energyT2(ops, P, sec)
%% timo.energyT2  Tensionless energy, residual (gradient) and contact pattern, written pointwise (independent of assemble):
%  dens = e th'^2/2 + a/(2 phi)(w'-th)^2 + k <w>_+^2/2 - q w;  E = sum wq*dens;  Es = strain energy (no load term).
%  R = dE/dP with the foundation derivative k <w>_+ ; chi = (w_g > 0).
f = timo.fields(ops, sec); W = ops.wq;
Pw = P(1:ops.nw); Pt = P(ops.nw + 1:end);
w = ops.B0*Pw; dw = ops.B1*Pw; th = ops.C0*Pt; dth = ops.C1*Pt;
wp = max(w, 0); chi = double(w > 0);
se = 0.5*f.e.*dth.^2 + 0.5*f.a/f.phi.*(dw - th).^2 + 0.5*f.k*wp.^2;
E = sum(W.*(se - f.q.*w)); Es = sum(W.*se);
gam = f.a/f.phi.*(dw - th);
Rw = ops.B1'*(W.*gam) + ops.B0'*(W.*(f.k*wp - f.q));
Rt = ops.C1'*(W.*f.e.*dth) - ops.C0'*(W.*gam);
R = [Rw; Rt];
end
