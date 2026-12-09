function R = applyK(b, f, chi, P)
%% beampinn.applyK  Tangent times vectors (contact indicator chi frozen), K not formed
o = b.ops;  W = o.wq';
Pw = P(:,1:o.nw);  Pt = P(:,o.nw+1:end);
w = Pw*o.B0';  V = f.a./f.phi.*(Pw*o.B1' - Pt*o.C0');
R = [(W.*V)*o.B1 + (W.*f.k.*chi.*w)*o.B0, (W.*f.e.*(Pt*o.C1'))*o.C1 - (W.*V)*o.C0];
end
