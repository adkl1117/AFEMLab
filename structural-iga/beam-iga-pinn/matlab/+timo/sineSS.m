function e = sineSS(p, br, phi, form, ngErr)
%% timo.sineSS  T0-b: simply supported, constant section, q = sin(pi x).  Relative L2 errors
%  of w, theta, V against the closed form (plan v3 5.6) evaluated with ngErr Gauss points/element.
if nargin < 5, ngErr = 10; end
ops = iga.operators(p, br, p + 1, form, true);
sec = struct('aFun', @(x) ones(size(x)), 'eFun', @(x) ones(size(x)), 'qFun', @(x) sin(pi*x), 'phi', phi, 'k', 0);
sol = timo.solve(ops, sec, 'simply');
oe = iga.operators(p, br, ngErr, form, true);
F = timo.fieldsGauss(oe, sol.P, sec);
x = oe.xi_g; W = oe.wq;
wex = (1/pi^4 + phi/pi^2)*sin(pi*x); thex = cos(pi*x)/pi^3; Vex = cos(pi*x)/pi;
rel = @(a, b) sqrt(sum(W.*(a - b).^2)/sum(W.*b.^2));
e.w = rel(F.w, wex); e.th = rel(F.th, thex); e.V = rel(F.V, Vex);
e.sol = sol; e.nel = oe.nel;
end
