function ops = operators(p, br, ng, form, skipFine)
%% iga.operators  Gauss-point and fine-grid basis matrices (L = 1, x = xi).
%  form 'mixed': w degree p, theta degree p-1 on the same breaks (not locking).
%  form 'equal': theta also degree p (locking counter-example).
if nargin < 4, form = 'mixed'; end
br = br(:)';
pt = p - 1; if strcmp(form, 'equal'), pt = p; end
Xw = iga.knots(p, br); Xt = iga.knots(pt, br);
nel = numel(br) - 1;
[gp, gw] = getGaussPointsAndWeightsOverUnitDomain(ng);
gp = gp(:); gw = gw(:);
[gp, ord] = sort(gp); gw = gw(ord);
xg = zeros(nel*ng, 1); wq = xg;
for e = 1:nel
    a = br(e); b = br(e + 1);
    ii = (e - 1)*ng + (1:ng);
    xg(ii) = (a + b)/2 + (b - a)/2*gp;
    wq(ii) = (b - a)/2*gw;
end
Bg = iga.basisMatrices(p, Xw, xg, 2);
Cg = iga.basisMatrices(pt, Xt, xg, 1);
if nargin < 5, skipFine = false; end
if skipFine
    ops = struct('p', p, 'pt', pt, 'form', form, 'breaks', br, 'nel', nel, 'ng', ng, ...
        'nw', size(Bg{1}, 2), 'nt', size(Cg{1}, 2), 'xi_g', xg, 'wq', wq, ...
        'B0', Bg{1}, 'B1', Bg{2}, 'B2', Bg{3}, 'C0', Cg{1}, 'C1', Cg{2}, 'knots_w', Xw, 'knots_t', Xt);
    ops.ndof = ops.nw + ops.nt;
    ops = timo.elemGrid(ops);
    return
end
% fine grid: uniform + log-spaced boundary-layer points at both ends
xl =logspace(-6, log10(0.05), 200)';
xf = unique([linspace(0, 1, 1001)'; xl; 1 - xl; 1e-12; 1 - 1e-12]);
xf = max(min(xf, 1), 0);
xf = unique(xf);
Bf = iga.basisMatrices(p, Xw, xf, 1);
Cf = iga.basisMatrices(pt, Xt, xf, 1);
ops = struct('p', p, 'pt', pt, 'form', form, 'breaks', br, 'nel', nel, 'ng', ng, ...
    'nw', size(Bg{1}, 2), 'nt', size(Cg{1}, 2), 'xi_g', xg, 'wq', wq, ...
    'B0', Bg{1}, 'B1', Bg{2}, 'B2', Bg{3}, 'C0', Cg{1}, 'C1', Cg{2}, ...
    'x_fine', xf, 'Bx0', Bf{1}, 'Bx1', Bf{2}, 'Cx0', Cf{1}, 'Cx1', Cf{2}, ...
    'knots_w', Xw, 'knots_t', Xt);
ops.ndof = ops.nw + ops.nt;
ops = timo.elemGrid(ops);
end
