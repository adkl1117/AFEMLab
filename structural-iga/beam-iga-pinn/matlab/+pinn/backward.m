function g = backward(net, A, dy)
%% pinn.backward  Gradient of a scalar loss w.r.t. net.theta, given dy = dLoss/dy
g = zeros(size(net.theta));
for l = numel(A):-1:1
    W = pinn.layer(net, l);  o = net.off(l,:);
    G = dy'*A{l};
    g(o(1)+(1:numel(G))) = G(:);
    g(o(2)+(1:size(dy,2))) = sum(dy,1)';
    if l > 1, dy = (dy*W).*(1 - A{l}.^2); end      % A{l} = tanh output of layer l-1
end
end
