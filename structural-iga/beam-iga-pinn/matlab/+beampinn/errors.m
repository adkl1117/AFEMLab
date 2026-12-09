function [e, contact] = errors(b, mu, P, Pref)
%% beampinn.errors  Relative L2 errors of w, th, M, V at the Gauss points, struct of
% (N x 1); contact = |discrete contact length error| (T2)
[F, G] = deal(fg(b,mu,P), fg(b,mu,Pref));  W = b.ops.wq;
for k = {'w','th','M','V'}
    e.(k{1}) = sqrt(((F.(k{1}) - G.(k{1})).^2*W)./(G.(k{1}).^2*W));
end
contact = abs((double(F.w > 0) - double(G.w > 0))*W);
end
function F = fg(b, mu, P)
o = b.ops;  f = beampinn.fields(b,mu);  Pw = P(:,1:o.nw);  Pt = P(:,o.nw+1:end);
F.w = Pw*o.B0';  F.th = Pt*o.C0';
F.M = -f.e.*(Pt*o.C1');  F.V = f.a./f.phi.*(Pw*o.B1' - F.th);
end
