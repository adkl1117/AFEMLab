function Pi = energy(u, f, wq)
%% energy  Potential energy of a T1 trial field, one scalar per parameter row.
density = 0.5*deepritz.energyDensity(u,f) - f.q.*u.w;
Pi = sum(density.*wq(:).',2);
end
