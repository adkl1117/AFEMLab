function R = applyK(d, s, P)
%% weakform.applyK  Internal virtual work for a batch: R(b,:) = (K(mu_b) P(b,:)')'
% Strain at the Gauss points, stress resultant, test functions. K is not formed.
w = d.weight';
k1 = P*d.K1';  k2 = P*d.K2';
R = ((s.D11.*k1 + s.D12.*k2).*w)*d.K1 + ((s.D12.*k1 + s.D22.*k2).*w)*d.K2 ...
  + d.G*d.As*(((P*d.G1').*w)*d.G1 + ((P*d.G2').*w)*d.G2) ...
  + d.E*d.A*((P*d.AX').*w)*d.AX + d.G*d.J*((P*d.TO').*w)*d.TO;
end
