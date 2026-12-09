function out = cane_solve(p, nel, phi, bckind, qFun, ng, xEval)
%% canebase.cane_solve  cane's equal-order 2D Timoshenko beam (read-only use) in the
%  non-dimensional units of the project: L = 1, EI = 1, kappa*G*A = 1/phi, w and q positive
%  in +y.  K comes from cane's computeStiffMtxIGATimoshenkoBeamLinear; the load vector is our
%  own (arbitrary q(x), explicit Gauss points: cane's loader only supports constant q and
%  reads int.ngaussLoad).  bckind: 'cantilever' | 'simply'.  DOF per control point: [ux uy beta].
%  Returns out.w, out.th at xEval (uy and beta; beta == theta for loads in +y, see conventions.md).
Xi = [0 0 1 1]; CP = [0 0 0 1; 1 0 0 1];
[Xi, CP, p] = degreeElevateBSplineCurve(1, Xi, CP, p - 1, '');
[Xi, CP] = knotRefineUniformlyBSplineCurve(nel, p, Xi, CP, '');
assert(numel(unique(Xi)) - 1 == nel, 'cane element count differs from requested');
ncp = size(CP, 1);
par.EYoung = 1; par.I = 1; par.A = 1; par.alpha = 1; par.GShear = 1/phi; par.Nu = 0; par.Aq = 1/phi; par.b = 1; par.h = 1;
patch.p = p; patch.Xi = Xi; patch.CP = CP; patch.isNURBS = false; patch.parameters = par;
patch.int.type = 'user'; patch.int.noGP = ng; patch.NBC = struct();
patch.DOFNumbering = reshape(1:3*ncp, 3, ncp)';
K = computeStiffMtxIGATimoshenkoBeamLinear([], [], [], [], [], [], patch, [], [], 1, 1, 1, 1, 0, 0, ...
    struct('timeDependence', 'steadyState'), false, '\t', '');
% load vector (uy dofs)
F = zeros(3*ncp, 1);
[gp, gw] = getGaussPointsAndWeightsOverUnitDomain(ng);
kn = unique(Xi);
for e = 1:numel(kn) - 1
    for g = 1:ng
        x = ((1 - gp(g))*kn(e) + (1 + gp(g))*kn(e + 1))/2;
        s = findKnotSpan(x, Xi, ncp);
        dR = computeIGABasisFunctionsAndDerivativesForCurve(s, p, x, Xi, CP, false, 1);
        idx = s - p:s;
        F(3*(idx - 1) + 2) = F(3*(idx - 1) + 2) + dR(:, 1)*qFun(x)*(kn(e + 1) - kn(e))/2*gw(g);
    end
end
switch bckind
    case 'cantilever', fixed = [1 2 3];
    case 'simply',     fixed = [1 2 3*(ncp - 1) + 2];
    otherwise, error('bc %s', bckind);
end
free = setdiff(1:3*ncp, fixed);
d = zeros(3*ncp, 1); d(free) = K(free, free)\F(free);
out.d = d; out.K = K; out.Xi = Xi; out.p = p;
if nargin >= 7 && ~isempty(xEval)
    w = zeros(numel(xEval), 1); th = w;
    for i = 1:numel(xEval)
        s = findKnotSpan(xEval(i), Xi, ncp);
        dR = computeIGABasisFunctionsAndDerivativesForCurve(s, p, xEval(i), Xi, CP, false, 0);
        idx = s - p:s;
        w(i) = dR(:, 1)'*d(3*(idx - 1) + 2); th(i) = dR(:, 1)'*d(3*(idx - 1) + 3);
    end
    out.w = w; out.th = th;
end
end
