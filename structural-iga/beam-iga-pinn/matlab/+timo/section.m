function sec = section(mu, cs)
%% timo.section  Problem definition.
%  T1: mu = [r, phi, k, a]    a(xi) = 1-(1-r) xi, e = a^3, q = 1 + a_load*xi.
%  T2: mu = [r, phi, k, xi_c] same section, q = exp(-((xi - xi_c)/0.05)^2) (load_width in params.json).
%  w, q positive downward.
if nargin < 2, cs = 'T1'; end
r = mu(1);
sec.mu = mu(:)'; sec.cs = cs;
sec.aFun = @(x) 1 - (1 - r)*x;
sec.eFun = @(x) (1 - (1 - r)*x).^3;
switch cs
    case 'T1', sec.qFun = @(x) 1 + mu(4)*x;
    case 'T2', xc = mu(4); sec.qFun = @(x) exp(-((x - xc)/0.05).^2);
    otherwise, error('unknown case %s', cs);
end
sec.phi = mu(2);
sec.k = mu(3);
end
