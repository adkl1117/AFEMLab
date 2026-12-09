function [ops, T, free, prm, sha] = prodOps(cs)
%% beamio.prodOps  Production operators of case cs ('T1' default, 'T2') from params.json.
if nargin < 1, cs = 'T1'; end
[prm, sha] = beamio.readParams();
d = prm.discretization.(cs);
br = iga.breaks(d.breaks);
ops = iga.operators(d.degree_w, br, d.n_gauss, 'mixed');
[T, free] = timo.bc(ops, cs);
end
