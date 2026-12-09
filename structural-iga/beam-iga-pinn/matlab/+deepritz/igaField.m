function u = igaField(ops, P)
%% igaField  Expand full IGA coefficients (one sample per row) at the rule points.
Pw = P(:,1:ops.nw);
Pt = P(:,ops.nw+1:end);
u = struct('w',Pw*ops.B0.', 'th',Pt*ops.C0.', ...
           'dw',Pw*ops.B1.', 'dth',Pt*ops.C1.');
end
