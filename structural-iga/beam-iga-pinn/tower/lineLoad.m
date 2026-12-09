function [qx, qy, info] = lineLoad(loadCase, prm, a, b, psiFun)
%% lineLoad
%
% Line load on the tower [N/m] as functions of the height z.
%
%  Input : loadCase : struct describing the load case
%                 .type = 'uniform' : test case with an analytical solution
%                         .q0     magnitude [N/m], same at every height
%                         .alpha  direction from the x-axis [deg]
%                 .type = 'wind'    : mean wind, strip theory
%                         .theta  wind direction from the x-axis [deg]
%                                 (direction the wind blows TOWARDS)
%                         .U_ref  mean wind speed at z_ref [m/s]
%                         .z0     roughness length [m]
%          prm  : parameters read from params.json
%          a, b : semi-axes of the ellipse (a along x at the base) [m]
%        psiFun : twist angle of the section psi(z) [deg], function handle
%
% Output : qx, qy : function handles, line load components q_x(z), q_y(z)
%          info   : struct with the direction [deg] and, for wind, the
%                   functions U(z), D(z) and q(z)
%
% Wind load (problem definition, Sec. 5):
%   mean wind profile (log law with Coriolis term, thesis Eq. 3.4)
%     U(z) = (u*/kappa) [ ln(z/z0) + 34.5 f z ]     for z >= z_min
%     U(z) = U(z_min)                               for z <  z_min
%     u*   = kappa U_ref / [ ln(z_ref/z0) + 34.5 f z_ref ]
%   drag line load (strip theory, force per metre in the wind direction)
%     q(z) = 1/2 rho_air U(z)^2 D C_D
%   local angle between the wind and the section's major axis (twist)
%     alpha(z) = theta - psi(z)
%   projected width of the ellipse seen by the wind
%     D(z) = 2 sqrt( a^2 sin^2(alpha) + b^2 cos^2(alpha) )
%   (alpha = 0: wind along the major axis, sees the minor axis, D = 2b)
%   The load acts in the wind direction theta at every height.
%   C_D is a constant placeholder; later C_D(alpha) from a table.
%
% The uniform test load does not depend on the geometry (no twist effect).

switch lower(loadCase.type)

    case 'uniform'
        info.direction = loadCase.alpha;
        qx = @(z) loadCase.q0*cosd(loadCase.alpha) + 0*z;
        qy = @(z) loadCase.q0*sind(loadCase.alpha) + 0*z;

    case 'wind'
        w     = prm.wind;
        kappa = w.kappa.value;      f    = w.f_coriolis.value;
        zRef  = w.z_ref.value;      zMin = w.z_min.value;
        rho   = w.rho_air.value;    CD   = w.CD.value;
        z0    = loadCase.z0;            th   = loadCase.theta;

        uStar = kappa*loadCase.U_ref/(log(zRef/z0) + 34.5*f*zRef);
        Ulog  = @(z) uStar/kappa*(log(z/z0) + 34.5*f*z);
        U     = @(z) Ulog(max(z, zMin));             % constant below z_min
        alph  = @(z) th - psiFun(z);                % local angle [deg]
        D     = @(z) 2*sqrt(a^2*sind(alph(z)).^2 + b^2*cosd(alph(z)).^2);
        q     = @(z) 0.5*rho*U(z).^2.*D(z)*CD;

        qx = @(z) q(z)*cosd(th);
        qy = @(z) q(z)*sind(th);
        info.direction = th;
        info.U = U;  info.q = q;  info.D = D;  info.uStar = uStar;

    otherwise
        error('Unknown load type "%s". Use ''uniform'' or ''wind''.', loadCase.type);
end

end
