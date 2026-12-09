function [K, f] = assemble(ops, fl, chi)
%% timo.assemble  Matrix assembly (plan v3 5.5); chi = contact indicator at Gauss points
%  (T1: 1, kept for the later tensionless extension).
if nargin < 3, chi = 1; end
if timo.useElem(ops)      % element-wise assembly adapted from solveStraightTimoshenkoBeam.m (default)
    [K, f] = timo.assembleElem(ops.grid, fl, chi); return
end
W = ops.wq;
s = W.*fl.a/fl.phi;
kk = W.*fl.k.*chi;
Kww = ops.B1'*(s.*ops.B1) + ops.B0'*(kk.*ops.B0);
Kwt = -ops.B1'*(s.*ops.C0);
Ktt = ops.C1'*((W.*fl.e).*ops.C1) + ops.C0'*(s.*ops.C0);
K = [Kww, Kwt; Kwt', Ktt];
K = (K + K')/2;
f = [ops.B0'*(W.*fl.q); zeros(ops.nt, 1)];
end
