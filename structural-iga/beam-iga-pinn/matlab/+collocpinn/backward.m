function g = backward(net, c, cy, cdy)
%% collocpinn.backward  Gradient of sum(cy.*y + cdy.*dy) w.r.t. net.theta
g = zeros(size(net.theta));
for l = numel(c.A):-1:1
    W = pinn.layer(net, l);  o = net.off(l,:);
    G = cy'*c.A{l} + cdy'*c.dA{l};
    g(o(1)+(1:numel(G))) = G(:);  g(o(2)+(1:size(cy,2))) = sum(cy,1)';
    if l > 1
        t = c.A{l};  s = 1 - t.^2;  ct = cy*W;  cdt = cdy*W;
        cy = ct.*s - 2*cdt.*t.*s.*c.dZ{l-1};  cdy = cdt.*s;
    end
end
end
