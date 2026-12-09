function ops = elemGrid(ops)
%% timo.elemGrid  Element/Gauss-point data for the element-wise assembly (adapted from solveStraightTimoshenkoBeam.m,
%  afem-lab-main, section 1 and the quadrature part of section 4).
%
%  As in solveStraightTimoshenkoBeam: the straight line is degree-elevated and knot-refined with the cane routines, once
%  at degree p (displacement w) and once at degree p-1 (rotation theta, form 'equal': p); the basis functions and their
%  derivatives come from findKnotSpan / computeIGABasisFunctionsAndDerivativesForCurve evaluated at the Gauss points of every
%  element, with the geometry mapping z = N_U' * CP (here x, L = 1) and the weight w = GW * detJxi * zXi.
%  Adaptations to the present problem: 2D (planar) beam, one curvature theta' and one shear strain w' - theta; the knots
%  are inserted at arbitrary breaks (knotRefineBSplineCurve instead of knotRefineUniformlyBSplineCurve) so the graded T1 mesh
%  is possible; the Gauss points are ordered by increasing xi inside every element (the data convention of the project).
%  Result: ops.grid with per-Gauss-point rows (G = nel*ng).
p = ops.p; pt = ops.pt; br = ops.breaks(:)'; ng = ops.ng; nel = ops.nel;
XiLin = [0 0 1 1]; CPLin = [0 0 0 1; 1 0 0 1];
[XiU, CPU] = refineLine(p, XiLin, CPLin, br);
[XiR, CPR] = refineLine(pt, XiLin, CPLin, br);
nU = size(CPU, 1); nR = size(CPR, 1);
[GP, GW] = getGaussPointsAndWeightsOverUnitDomain(ng);
[GP, ord] = sort(GP(:)); GW = GW(ord);
G = nel*ng;
g = struct('p', p, 'pt', pt, 'nel', nel, 'ng', ng, 'G', G, 'nU', nU, 'nR', nR, 'XiU', XiU, 'XiR', XiR, ...
    'iU', zeros(G, p + 1), 'iR', zeros(G, pt + 1), 'NU', zeros(G, p + 1), 'NUx', zeros(G, p + 1), ...
    'NR', zeros(G, pt + 1), 'NRx', zeros(G, pt + 1), 'w', zeros(G, 1), 'xg', zeros(G, 1));
knots = unique(XiU);
assert(numel(knots) - 1 == nel, 'element count of the refined knot vector differs from the breaks');
for e = 1:nel
    xiA = knots(e); xiB = knots(e + 1);
    for q = 1:ng
        gi = (e - 1)*ng + q;
        xi = (xiB - xiA)/2*GP(q) + (xiB + xiA)/2;
        detJxi = (xiB - xiA)/2;
        sU = findKnotSpan(xi, XiU, nU);
        dRU = computeIGABasisFunctionsAndDerivativesForCurve(sU, p, xi, XiU, CPU, false, 1);
        iU = sU - p:sU;
        zXi = dRU(:, 2)'*CPU(iU, 1);
        sR = findKnotSpan(xi, XiR, nR);
        dRR = computeIGABasisFunctionsAndDerivativesForCurve(sR, pt, xi, XiR, CPR, false, 1);
        iR = sR - pt:sR;
        g.iU(gi, :) = iU; g.iR(gi, :) = iR;
        g.NU(gi, :) = dRU(:, 1)'; g.NUx(gi, :) = dRU(:, 2)'/zXi;
        g.NR(gi, :) = dRR(:, 1)'; g.NRx(gi, :) = dRR(:, 2)'/zXi;
        g.w(gi) = GW(q)*detJxi*zXi;
        g.xg(gi) = dRU(:, 1)'*CPU(iU, 1);
    end
end
ops.grid = g;
end

function [Xi, CP] = refineLine(pdeg, Xi0, CP0, br)
% degree elevation of the line (as in solveStraightTimoshenkoBeam: elevate first, then insert knots -> maximal smoothness)
[Xi, CP] = degreeElevateBSplineCurve(1, Xi0, CP0, pdeg - 1, '');
if numel(br) > 2, [Xi, CP] = knotRefineBSplineCurve(pdeg, Xi, CP, br(2:end - 1), ''); end
end
