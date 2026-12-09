function u = field(m, mu, x, withDerivatives)
%% field  Deep Ritz admissible trial fields, with B parameter rows and G point columns.
% The tangent is with respect to physical x. Each network column is a point,
% with the G points of each sample contiguous for reshape back to B x G.
if nargin < 3, x = m.b.ops.xi_g; end
if nargin < 4, withDerivatives = true; end
x = x(:).';
B = size(mu,1);
G = numel(x);
s = beampinn.amplitude(m.b,mu,m.p.amp,m.p.coef);
h = [repmat(2*x - 1,1,B); repelem(beampinn.normalize(m.b,mu).',1,G)];
if withDerivatives
    t = [2*ones(1,B*G); zeros(4,B*G)];    % d(2*x - 1)/dx = 2
end
if strcmp(m.p.features,'bl')
    r = mu(:,1);
    sk = mu(:,2).*mu(:,3);
    ls0 = sqrt(1./sk);
    ls1 = sqrt(r./sk);
    lb0 = (1./mu(:,3)).^(1/4);
    lb1 = (r.^3./mu(:,3)).^(1/4);
    z = [flat(exp(-x./ls0)); flat(exp(-(1-x)./ls1)); ...
         flat(exp(-x./lb0)); flat(exp(-(1-x)./lb1))];
    h = [h; z];
    if withDerivatives
        rates = [-1./ls0, 1./ls1, -1./lb0, 1./lb1];
        t = [t; z.*repelem(rates.',1,G)];
    end
end
L = numel(m.net.sizes) - 1;
for layer = 1:L
    [W, bias] = pinn.layer(m.net,layer);
    h = W*h + bias;
    if withDerivatives, t = W*t; end
    if layer < L
        h = tanh(h);
        if withDerivatives, t = (1 - h.^2).*t; end
    end
end
Nw = reshape(h(1,:),G,B).';
Nt = reshape(h(2,:),G,B).';
shapeW = x.*(1 - x);
u.w = s.*(shapeW.*Nw);
u.th = s.*(x.*Nt);
if withDerivatives
    dNw = reshape(t(1,:),G,B).';
    dNt = reshape(t(2,:),G,B).';
    u.dw = s.*((1 - 2*x).*Nw + shapeW.*dNw);
    u.dth = s.*(Nt + x.*dNt);
end
end

function row = flat(A)
row = reshape(A.',1,[]);
end
