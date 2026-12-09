function [val, grad] = terms(m, xi, mu, lam, tr, want)
%% collocpinn.terms  Five loss terms and the gradient of sum(lam.*terms)
% Strong form (a = e^(1/3)): w' = th + phi V/a, th' = -M/e, M' = V, V' = k w - q.
% want = j: gradient of term j only (adaptive weights); otherwise weighted sum.
[F, x] = collocpinn.fields(m, xi, mu, true);  D = x.dF;  S = x.S;
a = 1 - (1 - mu(:,1)).*xi;  e = a.^3;  q = 1 + mu(:,4).*xi;  phi = mu(:,2);  k = mu(:,3);
kw = k.*S(:,1) + 1e-30;  n = numel(xi);
r = cat(3, (D(:,:,1) - F(:,:,2) - phi.*F(:,:,4)./a)./S(:,2), ...
           (D(:,:,2) + F(:,:,3)./e)./S(:,2), ...
           (D(:,:,3) - F(:,:,4))./S(:,3), ...
           (D(:,:,4) - k.*F(:,:,1) + q)./kw);
val = zeros(1,5);  for j = 1:4, val(j) = sum(r(:,:,j).^2,'all')/n; end
wt = lam;  if nargin > 5 && ~isempty(want), wt = zeros(1,5);  wt(want) = 1; end
grad = zeros(size(m.net.theta));
if nargout > 1
    h = 2*r.*reshape(wt(1:4),1,1,4)/n;          % dLoss/dr
    cF = cat(3, -h(:,:,4).*k./kw, -h(:,:,1)./S(:,2), h(:,:,2)./(e.*S(:,2)), ...
                -h(:,:,1).*phi./(a.*S(:,2)) - h(:,:,3)./S(:,3));
    cD = cat(3, h(:,:,1)./S(:,2), h(:,:,2)./S(:,2), h(:,:,3)./S(:,3), h(:,:,4)./kw);
    grad = collocpinn.backward(m.net, x.c, reshape(cF.*x.g + cD.*x.gd,n,4), reshape(cD.*x.g,n,4));
end
if ~isempty(tr)
    o = m.b.ops;  N = size(tr.MU,1);  f = beampinn.fields(m.b, tr.MU);
    Pw = tr.P(:,1:o.nw);  Pt = tr.P(:,o.nw+1:end);  th = Pt*o.C0';
    H = cat(3, Pw*o.B0', th, -f.e.*(Pt*o.C1'), f.a./f.phi.*(Pw*o.B1' - th));
    [F, x] = collocpinn.fields(m, o.xi_g', tr.MU, false);
    E = (F - H)./reshape(x.S,N,1,4).^2.*o.wq';
    val(5) = sum((F - H).*E,'all')/N;
    if nargout > 1 && wt(5) ~= 0
        cF = reshape(2*wt(5)/N*E.*x.g, [], 4);
        grad = grad + collocpinn.backward(m.net, x.c, cF, zeros(size(cF)));
    end
end
end
