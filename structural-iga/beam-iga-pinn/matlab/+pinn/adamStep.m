function [theta, st] = adamStep(theta, g, st, lr)
%% pinn.adamStep  Adam = AdamW with zero weight decay (PyTorch defaults)
if isempty(st), st = struct('t',0,'m',zeros(size(g)),'v',zeros(size(g))); end
st.t = st.t + 1;
st.m = 0.9*st.m + 0.1*g;
st.v = 0.999*st.v + 0.001*g.^2;
theta = theta - lr/(1 - 0.9^st.t)*st.m./(sqrt(st.v)/sqrt(1 - 0.999^st.t) + 1e-8);
end
