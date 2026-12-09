function [K,F] = assembleOperators(op,prm,mu)
% Reassemble exclusively from exported basis data and group section/load laws.
psiFun = @(z) mu(1)*z/op.H;
wind = struct('type','wind','theta',mu(2),'U_ref',op.U_ref,'z0',mu(3));
[qx,qy] = lineLoad(wind,prm,op.a,op.b,psiFun);
K = zeros(op.nDOF); F = zeros(op.nDOF,1);
for k = 1:numel(op.z)
    z = op.z(k); w = op.weight(k); loc = op.loc_idx1(:,k);
    sec = ellipseSectionProperties(op.a,op.b,op.nu,psiFun(z));
    D = op.E*[sec.Iyy sec.Ixy; sec.Ixy sec.Ixx];
    Bk = op.Bk(:,:,k); Bg = op.Bg(:,:,k); Ba = op.Ba(:,:,k); Bt = op.Bt(:,:,k);
    Ke = Bk'*D*Bk + op.G*sec.As*(Bg'*Bg) + op.E*sec.A*(Ba'*Ba) + op.G*sec.J*(Bt'*Bt);
    K(loc,loc) = K(loc,loc)+Ke*w;
    ux = op.ux_idx1(:,k); uy = op.uy_idx1(:,k); NU = op.NU(:,k);
    F(ux) = F(ux)+NU*qx(z)*w; F(uy) = F(uy)+NU*qy(z)*w;
end
end
