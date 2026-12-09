function m = model(net, d)
%% twistpinn.model  Network + whitened output map (as Predictor in train.py)
% P(active) = scale * T z,  T = inv(L'), K(mu_ref) = L L', mu_ref = [120 45 0.04]
[K, F] = weakform.matrices(d, [120 45 0.04]);  a = d.active;
m.net = net;  m.d = d;
m.L = chol(K(a,a), 'lower');
m.T = m.L'\eye(numel(a));
m.scale = norm(m.T'*F(a));
end
