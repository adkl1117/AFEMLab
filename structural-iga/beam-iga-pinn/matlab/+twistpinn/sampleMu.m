function mu = sampleMu(n, stream)
%% twistpinn.sampleMu  Uniform samples of (psi, theta, z0)
mu = rand(stream,n,3).*[240 360 0.09] + [0 0 0.01];
end
