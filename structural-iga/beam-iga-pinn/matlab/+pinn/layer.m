function [W, b] = layer(net, l)
%% pinn.layer  Weight matrix (out x in) and bias (out x 1) of layer l
n = net.sizes(l);  m = net.sizes(l+1);  o = net.off(l,:);
W = reshape(net.theta(o(1)+(1:m*n)), m, n);  b = net.theta(o(2)+(1:m));
end
