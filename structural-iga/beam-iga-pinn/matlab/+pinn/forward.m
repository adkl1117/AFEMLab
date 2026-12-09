function [y, A] = forward(net, x)
%% pinn.forward  Rows of x are samples; A{l} = input of layer l (for backward)
L = numel(net.sizes) - 1;  A = cell(1,L);
for l = 1:L
    A{l} = x;  [W, b] = pinn.layer(net, l);
    x = x*W' + b';
    if l < L, x = tanh(x); end
end
y = x;
end
