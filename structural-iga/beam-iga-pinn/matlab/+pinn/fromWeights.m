function net = fromWeights(par)
%% pinn.fromWeights  Network from a cell {W1 b1 W2 b2 ...}, W (out x in)
L = numel(par)/2;  net.sizes = size(par{1},2);
net.off = zeros(L,2);  k = 0;  th = cell(1,2*L);
for l = 1:L
    W = par{2*l-1};  b = par{2*l};  net.sizes(l+1) = size(W,1);
    net.off(l,:) = [k, k + numel(W)];  k = k + numel(W) + numel(b);
    th{2*l-1} = W(:);  th{2*l} = b(:);
end
net.theta = vertcat(th{:});
end
