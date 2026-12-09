function [P, c] = predict(m, mu)
%% beampinn.predict  Full control-point rows; c holds what backprop needs
b = m.b;  p = m.p;
[z, c.A] = pinn.forward(m.net, beampinn.normalize(b, mu));
c.s = beampinn.amplitude(b, mu, p.amp, p.coef);
c.D = 1./sqrt(1 + (mu(:,3) - p.kbar).*p.nu');
P = ((z.*c.D)*p.Q0'.*c.s)*b.T';
end
