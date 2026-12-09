function F = fieldsFine(ops, P, sec)
%% timo.fieldsFine  w, theta, M, V on the fine grid (M = -e theta', V = (a/phi)(w' - theta)).
Pw = P(1:ops.nw); Pt = P(ops.nw + 1:end);
x = ops.x_fine;
F.x = x;
F.w = ops.Bx0*Pw; F.dw = ops.Bx1*Pw;
F.th = ops.Cx0*Pt; F.dth = ops.Cx1*Pt;
F.M = -sec.eFun(x).*F.dth;
F.V = sec.aFun(x)/sec.phi.*(F.dw - F.th);
end
