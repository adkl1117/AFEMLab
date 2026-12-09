function ops = refOps(cs, extraLevel)
%% beamio.refOps  Reference operators. T1: p = 5 on the reference breaks bisected 3 times (+extraLevel).
%  T2: p = 5 on 512 uniform elements; extraLevel = 1 gives the 1024-element self-check.
if nargin < 1, cs = 'T1'; end
if nargin < 2, extraLevel = 0; end
prm = beamio.readParams();
r = prm.reference.(cs);
if strcmp(cs, 'T1')
    br = iga.refineBreaks(iga.breaks(r.breaks), r.breaks_refine_levels + extraLevel);
else
    n = r.breaks.n*2^extraLevel; br = iga.breaks(struct('type', 'uniform', 'n', n));
end
ops = iga.operators(r.degree_w, br, r.degree_w + 1, 'mixed');
end
