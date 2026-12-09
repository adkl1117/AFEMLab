function N = basisMatrices(p, Xi, x, nd)
%% iga.basisMatrices  B-spline basis and derivatives (wrt xi) at points x via cane.
%  N{d+1} is (numel(x) x ncp) for derivative order d = 0..nd (dense).
x = x(:); ncp = numel(Xi) - p - 1;
N = cell(1, nd + 1);
for d = 1:nd + 1, N{d} = zeros(numel(x), ncp); end
for i = 1:numel(x)
    s = findKnotSpan(x(i), Xi, ncp);
    dR = computeIGABasisFunctionsAndDerivativesForCurve(s, p, x(i), Xi, [], false, nd);
    idx = s - p:s;
    for d = 1:nd + 1, N{d}(i, idx) = dR(:, d)'; end
end
end
