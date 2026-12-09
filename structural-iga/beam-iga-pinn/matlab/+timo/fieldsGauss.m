function F = fieldsGauss(ops, P, sec)
%% timo.fieldsGauss  Same fields at the Gauss points (used for L2 errors).
Pw = P(1:ops.nw); Pt = P(ops.nw + 1:end);
x = ops.xi_g;
F.x = x; F.w = ops.B0*Pw; F.dw = ops.B1*Pw; F.th = ops.C0*Pt; F.dth = ops.C1*Pt;
F.M = -sec.eFun(x).*F.dth; F.V = sec.aFun(x)/sec.phi.*(F.dw - F.th);
end
