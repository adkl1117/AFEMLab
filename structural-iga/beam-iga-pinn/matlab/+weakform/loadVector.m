function F = loadVector(d, s)
%% weakform.loadVector  External virtual work, rows F(b,:)
w = d.weight';
F = (s.qx.*w)*d.UX + (s.qy.*w)*d.UY;
end
