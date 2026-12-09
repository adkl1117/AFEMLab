function [K, F] = matrices(d, mu)
%% weakform.matrices  K, F of the discrete weak form for one mu (1 x 3)
% Not used by the training loss; for reference solutions, whitening, checks.
s = weakform.fields(d, mu);  w = d.weight;
t = @(A,c,B) A'*(c.*B);
K = t(d.K1,w.*s.D11',d.K1) + t(d.K2,w.*s.D22',d.K2) ...
  + t(d.K1,w.*s.D12',d.K2) + t(d.K2,w.*s.D12',d.K1) ...
  + d.G*d.As*(t(d.G1,w,d.G1) + t(d.G2,w,d.G2)) ...
  + d.E*d.A*t(d.AX,w,d.AX) + d.G*d.J*t(d.TO,w,d.TO);
F = weakform.loadVector(d, s)';
end
