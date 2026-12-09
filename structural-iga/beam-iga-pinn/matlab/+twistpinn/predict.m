function [P, A] = predict(m, mu)
%% twistpinn.predict  Control values (B x nDOF); A = layer inputs for backprop
[z, A] = pinn.forward(m.net, twistpinn.inputs(mu));
P = zeros(size(mu,1), m.d.nDOF);
P(:, m.d.active) = z*m.T'*m.scale;
end
