function [val, grad, P] = loss(m, mu, mode)
%% twistpinn.loss  Label-free losses with hand-written gradient
% 'weak'   : mean_b || T' R_a ||^2 / scale^2,   R = K P - F (weak-form residual)
% 'energy' : mean_b Pi(P) / scale^2,            Pi = P'KP/2 - F'P
d = m.d;  a = d.active;  B = size(mu,1);
[P, A] = twistpinn.predict(m, mu);
s = weakform.fields(d, mu);
switch mode
    case 'weak'
        R = weakform.residualBatch(d, s, P);
        r = R(:,a)*m.T;                             % test functions = columns of T
        val = sum(r.^2,'all')/(B*m.scale^2);
        if nargout > 1                              % dLoss/dP = 2 K T T' R
            V = zeros(B, d.nDOF);  V(:,a) = r*m.T';
            dP = 2*weakform.applyK(d, s, V)/(B*m.scale^2);
        end
    case 'energy'
        KP = weakform.applyK(d, s, P);  F = weakform.loadVector(d, s);
        val = sum((0.5*KP - F).*P,'all')/(B*m.scale^2);
        dP = (KP - F)/(B*m.scale^2);
    otherwise
        error('unknown mode %s', mode);
end
if nargout > 1
    grad = pinn.backward(m.net, A, dP(:,a)*m.T*m.scale);   % chain rule P -> z
end
end
