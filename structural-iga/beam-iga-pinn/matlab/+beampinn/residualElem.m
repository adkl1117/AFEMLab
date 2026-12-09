function [r, loc] = residualElem(b, f, e, P)
%% beampinn.residualElem  Weak-form residual of element e, ONE parameter set
% f = beampinn.fields(b, mu) with mu 1 x 4, P (ndof x 1).
g = b.ops.grid;  nu = g.p + 1;  nr = g.pt + 1;  r = zeros(nu + nr, 1);
for gi = (e-1)*g.ng + (1:g.ng)
    loc = [g.iU(gi,:), g.nU + g.iR(gi,:)];  p = P(loc);
    Bk = [zeros(1,nu), g.NRx(gi,:)];            % th'
    Bg = [g.NUx(gi,:), -g.NR(gi,:)];            % w' - th
    Bw = [g.NU(gi,:), zeros(1,nr)];             % w
    w = Bw*p;  if strcmp(b.cs,'T2'), w = max(w,0); end
    m = f.e(gi)*(Bk*p);  v = f.a(gi)/f.phi*(Bg*p);
    r = r + (Bk'*m + Bg'*v + Bw'*(f.k*w - f.q(gi)))*g.w(gi);
end
end
