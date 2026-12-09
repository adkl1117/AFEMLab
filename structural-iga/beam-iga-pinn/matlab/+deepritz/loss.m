function [value, gradient] = loss(m, mu, blockSize)
%% loss  Mean Pi/s^2 and, when requested, its packed parameter gradient.
% Independent parameter rows are traced in blocks to bound peak AD memory.
% Each block contributes its share of the same full-batch objective.
if nargin < 3, blockSize = 64; end
B = size(mu,1);
value = 0;
wantGradient = nargout > 1;
if wantGradient
    theta = dlarray(m.net.theta);
    gradient = zeros(size(m.net.theta));
end
for first = 1:blockSize:B
    ids = first:min(first + blockSize - 1,B);
    batch = mu(ids,:);
    f = beampinn.fields(m.b,batch);
    s = beampinn.amplitude(m.b,batch,m.p.amp,m.p.coef);
    if wantGradient
        [v,g] = dlfeval(@blockGradient,theta,m,batch,f,s);
        gradient = gradient + extractdata(g)/B;
        v = extractdata(v);
    else
        v = blockLoss(m,batch,f,s);
    end
    value = value + v/B;
end
end

function [v,g] = blockGradient(theta,m,mu,f,s)
m.net.theta = theta;
v = blockLoss(m,mu,f,s);
g = dlgradient(v,theta);
end

function v = blockLoss(m,mu,f,s)
u = deepritz.field(m,mu);
Pi = deepritz.energy(u,f,m.b.ops.wq);
v = sum(Pi./s.^2,1);
end
