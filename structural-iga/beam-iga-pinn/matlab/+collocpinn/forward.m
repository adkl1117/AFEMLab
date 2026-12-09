function [y, dy, c] = forward(net, x, dx)
%% collocpinn.forward  tanh MLP value and directional derivative (tangent dx)
L = numel(net.sizes) - 1;  c = struct('A',{cell(1,L)},'dA',{cell(1,L)},'dZ',{cell(1,L)});
for l = 1:L
    c.A{l} = x;  c.dA{l} = dx;  [W, b] = pinn.layer(net, l);
    x = x*W' + b';  dx = dx*W';
    if l < L, c.dZ{l} = dx;  x = tanh(x);  dx = (1 - x.^2).*dx; end
end
y = x;  dy = dx;
end
