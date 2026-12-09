function net = mlpInit(sizes, lastStd, stream)
%% pinn.mlpInit  tanh MLP, parameters in one column vector net.theta
% Same distributions as PyTorch nn.Linear: weights and biases uniform in
% +-1/sqrt(fan_in); last layer weights N(0,lastStd^2), bias 0. lastStd = []
% keeps the default for the last layer too.
net.sizes = sizes;  L = numel(sizes) - 1;  net.off = zeros(L,2);  k = 0;  th = cell(1,2*L);
for l = 1:L
    n = sizes(l);  m = sizes(l+1);  r = 1/sqrt(n);
    W = (2*rand(stream,m,n) - 1)*r;  b = (2*rand(stream,m,1) - 1)*r;
    if l == L && ~isempty(lastStd)
        W = lastStd*randn(stream,m,n);  b(:) = 0;
    end
    net.off(l,:) = [k, k + m*n];  k = k + m*n + m;
    th{2*l-1} = W(:);  th{2*l} = b;
end
net.theta = vertcat(th{:});
end
