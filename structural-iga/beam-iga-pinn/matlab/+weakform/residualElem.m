function [r, loc] = residualElem(d, s, e, P)
%% weakform.residualElem  Weak-form residual of element e for ONE parameter set
% s = weakform.fields(d, mu) with mu 1 x 3; P (nDOF x 1) control values.
% r(i) = weak form tested with the i-th local basis function; loc = its dofs.
gps = find(d.elem == e)';
loc = d.loc(:,gps(1));  p = P(loc);  r = zeros(numel(loc),1);
nu = size(d.NU,1);
for g = gps
    Bk = d.Bk(:,:,g);  Bg = d.Bg(:,:,g);  Ba = d.Ba(:,:,g);  Bt = d.Bt(:,:,g);
    % trial side: strains -> stress resultants
    m  = [s.D11(g) s.D12(g); s.D12(g) s.D22(g)]*(Bk*p);      % bending moments
    v  = d.G*d.As*(Bg*p);                                    % shear forces
    n  = d.E*d.A*(Ba*p);                                     % axial force
    t  = d.G*d.J*(Bt*p);                                     % torque
    % test side: virtual strains times stress resultants (internal work)
    r = r + (Bk'*m + Bg'*v + Ba'*n + Bt'*t)*d.weight(g);
    % minus external virtual work of the line load
    iu = 1:nu;  iv = nu + iu;
    r(iu) = r(iu) - d.NU(:,g)*s.qx(g)*d.weight(g);
    r(iv) = r(iv) - d.NU(:,g)*s.qy(g)*d.weight(g);
end
end
