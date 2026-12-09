function sec = ellipseSectionProperties(a, b, nu, angle)
%% ellipseSectionProperties
%
% Section properties of a solid ellipse with semi-axes a and b, centroid at
% the origin, rotated counter-clockwise (seen from above) by "angle" about
% the beam axis. For angle = 0, a lies along x and b along y.
%
%  Input :  a, b : semi-axes [m]
%             nu : Poisson ratio (only used for the shear coefficient)
%          angle : rotation of the section [deg] (optional, default 0)
%
% Output :   sec : struct with
%                  .A      cross-section area                [m^2]
%                  .Iyy    int x^2 dA -> bending in x        [m^4]
%                  .Ixx    int y^2 dA -> bending in y        [m^4]
%                  .Ixy    int xy dA  (coupling)             [m^4]
%                  .J      Saint-Venant torsion constant     [m^4]
%                  .kShear shear coefficient                 [-]
%                  .As     shear area kShear*A, same in x, y [m^2]
%
% Rotation: the tensor of second moments T = int [x^2 xy; xy y^2] dA
% rotates as T = Q T0 Q', Q = [cos -sin; sin cos], T0 = diag(Iyy0, Ixx0):
%   Iyy = Iyy0 cos^2 + Ixx0 sin^2
%   Ixx = Iyy0 sin^2 + Ixx0 cos^2
%   Ixy = (Iyy0 - Ixx0) sin cos
% A, J and As do not change under rotation.
%
% Assumptions [A]: the shear coefficient is the value for a solid circle,
% 6(1+nu)/(7+6nu), and the same shear area is used in both directions.

if nargin < 4
    angle = 0;
end

Iyy0 = pi/4*a^3*b;                     % about the section's own axes
Ixx0 = pi/4*a*b^3;
c = cosd(angle);  s = sind(angle);

sec.A      = pi*a*b;
sec.Iyy    = Iyy0*c^2 + Ixx0*s^2;
sec.Ixx    = Iyy0*s^2 + Ixx0*c^2;
sec.Ixy    = (Iyy0 - Ixx0)*s*c;
sec.J      = pi*a^3*b^3/(a^2 + b^2);
sec.kShear = 6*(1 + nu)/(7 + 6*nu);
sec.As     = sec.kShear*sec.A;

end
