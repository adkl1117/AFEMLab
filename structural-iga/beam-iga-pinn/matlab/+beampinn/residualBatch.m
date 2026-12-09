function [R, chi, Pi] = residualBatch(b, f, P, tau)
%% beampinn.residualBatch  Residual, contact indicator and energy; rows = samples
% tau (B x 1, optional): smooth contact tau*softplus(w/tau) instead of max(w,0).
o = b.ops;  W = o.wq';
Pw = P(:,1:o.nw);  Pt = P(:,o.nw+1:end);
w = Pw*o.B0';  dw = Pw*o.B1';  th = Pt*o.C0';  dth = Pt*o.C1';
if strcmp(b.cs,'T1')
    chi = ones(size(w));  wp = w;  dp = chi;
elseif nargin < 4 || isempty(tau)
    chi = double(w > 0);  wp = max(w,0);  dp = chi;
else
    t = w./tau;  wp = tau.*(max(t,0) + log1p(exp(-abs(t))));  dp = 1./(1 + exp(-t));  chi = dp;
end
V = f.a./f.phi.*(dw - th);  M = f.e.*dth;
R = [(W.*V)*o.B1 + (W.*(f.k.*wp.*dp - f.q))*o.B0, (W.*M)*o.C1 - (W.*V)*o.C0];
if nargout > 2
    Pi = (0.5*M.*dth + 0.5*V.*(dw - th) + 0.5*f.k.*wp.^2 - f.q.*w)*o.wq;
end
end
