function f = fields(ops, sec)
%% timo.fields  Section/load fields at the Gauss points.
x = ops.xi_g;
f = struct('a', sec.aFun(x), 'e', sec.eFun(x), 'q', sec.qFun(x), 'phi', sec.phi, 'k', sec.k);
end
