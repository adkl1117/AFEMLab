function R = residual(ops, P, sec)
%% timo.residual  Gradient of the energy wrt all control points, written pointwise
%  (independent of timo.assemble, so it also checks the assembly).
f = timo.fields(ops, sec);
W = ops.wq;
Pw = P(1:ops.nw); Pt = P(ops.nw + 1:end);
w = ops.B0*Pw; dw = ops.B1*Pw; th = ops.C0*Pt; dth = ops.C1*Pt;
gam = f.a/f.phi.*(dw - th);
Rw = ops.B1'*(W.*gam) + ops.B0'*(W.*(f.k*w - f.q));
Rt = ops.C1'*(W.*f.e.*dth) - ops.C0'*(W.*gam);
R = [Rw; Rt];
end
