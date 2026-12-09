function [val, grad, P] = loss(m, mu, mode, opt)
%% beampinn.loss  Physics and data losses with hand-written gradient
% 'energy': mean Pi/s^2
% 'weak'  : mean || D^(-1/2) Q0' T' R ||^2 / s^2   (Galerkin residual tested with
%           the whitened basis; tangent uses the current contact indicator)
% 'data'  : mean || Q0inv (Pfree - Pfree*) / s ||^2 on opt.tr
% 'hybrid': energy on mu + opt.beta * data
arguments
    m struct
    mu double
    mode char
    opt.tr = []
    opt.beta = 1
    opt.tauFactor = []
end
switch mode
    case 'hybrid'
        [v1,g1,P] = beampinn.loss(m, mu, 'energy', tauFactor=opt.tauFactor);
        [v2,g2] = beampinn.loss(m, mu, 'data', tr=opt.tr);
        val = v1 + opt.beta*v2;  grad = g1 + opt.beta*g2;  return
    case 'data'
        mu = opt.tr.MU;
end
b = m.b;  p = m.p;  B = size(mu,1);
[P, c] = beampinn.predict(m, mu);  s = c.s;
switch mode
    case 'energy'
        tau = [];  if ~isempty(opt.tauFactor), tau = opt.tauFactor*s; end
        [R, ~, Pi] = beampinn.residualBatch(b, beampinn.fields(b,mu), P, tau);
        val = mean(Pi./s.^2);  dP = R./(B*s.^2);
    case 'weak'
        f = beampinn.fields(b, mu);
        [R, chi] = beampinn.residualBatch(b, f, P);
        r = ((R*b.T)*p.Q0).*c.D;
        val = mean(sum(r.^2,2)./s.^2);
        dP = beampinn.applyK(b, f, chi, ((r.*c.D)*p.Q0')*b.T').*(2./(B*s.^2));
    case 'data'
        dy = ((P(:,b.free) - opt.tr.P(:,b.free))./s)*p.Q0inv';
        val = mean(sum(dy.^2,2));
        dP = zeros(size(P));  dP(:,b.free) = 2/B*(dy*p.Q0inv)./s;
    otherwise
        error('unknown mode %s', mode);
end
if nargout > 1
    grad = pinn.backward(m.net, c.A, (((dP*b.T).*s)*p.Q0).*c.D);
end
end
