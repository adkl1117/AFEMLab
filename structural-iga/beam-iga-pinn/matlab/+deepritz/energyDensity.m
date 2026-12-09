function density = energyDensity(u, f)
%% energyDensity  Squared energy-norm integrand for a trial field or field error.
gamma = u.dw - u.th;
density = f.e.*u.dth.^2 + (f.a./f.phi).*gamma.^2 + f.k.*u.w.^2;
end
