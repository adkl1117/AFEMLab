function s = fields(d, mu)
%% weakform.fields  Section stiffness and wind load at all Gauss points
% mu (B x 3) = [psi deg, theta deg, z0 m]; every output is B x n. Same laws as
% ellipseSectionProperties.m and lineLoad.m of the group code, vectorised.
z = d.z';  psi = mu(:,1).*z/d.H;  th = mu(:,2);  z0 = mu(:,3);
co = cosd(psi);  si = sind(psi);
s.D11 = d.E*(d.Iyy0*co.^2 + d.Ixx0*si.^2);
s.D22 = d.E*(d.Iyy0*si.^2 + d.Ixx0*co.^2);
s.D12 = d.E*(d.Iyy0 - d.Ixx0)*si.*co;
zc = max(z, d.zMin);
U  = d.Uref*(log(zc./z0) + 34.5*d.f*zc)./(log(d.zRef./z0) + 34.5*d.f*d.zRef);
al = th - psi;
q  = 0.5*d.rho*U.^2.*(2*sqrt(d.a^2*sind(al).^2 + d.b^2*cosd(al).^2))*d.CD;
s.qx = q.*cosd(th);  s.qy = q.*sind(th);
end
