function T4generateData()
c = twist.context();
dest = fullfile(c.beam,'data','v3_elem','T4');
counts = [30 60 120 200]; seeds = [40130 40160 40220 41200];
for setno = 1:numel(counts)
    N = counts(setno); rng(seeds(setno),'twister');
    X = zeros(N,3);
    for j = 1:3, X(:,j) = (randperm(N)' - rand(N,1))/N; end
    mu = X.*[240 360 0.09] + [0 0 0.01];
    dU = zeros(N,18,3); dR = zeros(N,17,3);
    qoi = zeros(N,7); base_check = zeros(N,4); solve_seconds = zeros(N,1);
    agreement = zeros(N,2);
    for i = 1:N
        design.psi = mu(i,1);
        wind = struct('type','wind','theta',mu(i,2),'U_ref',c.Uref,'z0',mu(i,3));
        tic; original = solveStraightTimoshenkoBeam(c.prm,c.E,c.nu,c.pU,c.nel,wind,design); solve_seconds(i)=toc;
        out = twist.solveReference(c.prm,c.E,c.nu,c.pU,c.nel,wind,design);
        agreement(i,:) = [norm(out.u-original.u,'fro')/norm(original.u,'fro'), norm(out.mBase-original.mBase)/norm(original.mBase)];
        assert(all(isfinite(agreement(i,:))) && all(agreement(i,:) <= 1e-12), 'Wrapper disagreement at sample %d',i);
        dU(i,:,:) = out.dU; dR(i,:,:) = out.dR;
        u = original.u(end,1:2);
        qoi(i,:) = [u norm(u) dot(u,[cosd(wind.theta) sind(wind.theta)]) out.energy original.mBase(:)'];
        base_check(i,:) = [original.mBase(:)' sum(out.F(1:3:3*size(out.dU,1))) sum(out.F(2:3:3*size(out.dU,1)))];
    end
    if setno < 4, name = sprintf('train_N%d.mat',N); else, name = 'test_N200.mat'; end
    details = struct('seed',seeds(setno),'N',N,'sampling','independent randomized LHS', ...
        'mu_columns',{{'psi_deg','theta_deg','z0_m'}}, ...
        'qoi_columns',{{'tip_ux_m','tip_uy_m','tip_magnitude_m','tip_along_wind_m','strain_energy_J','base_m1_Nm','base_m2_Nm'}}, ...
        'base_check_columns',{{'base_m1_Nm','base_m2_Nm','external_resultant_x_N','external_resultant_y_N'}}, ...
        'dU_dR_layout','sample, control point, component; group ordering', ...
        'agreement_columns',{{'u_fro_relative','mBase_2norm_relative'}}, ...
        'solve_seconds','tic/toc original solver including postprocessing', 'U_ref_m_per_s',c.Uref);
    meta = twist.metadata(c,'T4generateData',details);
    save(fullfile(dest,name),'mu','dU','dR','qoi','base_check','solve_seconds','agreement','meta','-v7');
    fprintf('%s N=%d seed=%d max_u=%.17g max_m=%.17g mean_s=%.6g median_s=%.6g\n',name,N,seeds(setno),max(agreement(:,1)),max(agreement(:,2)),mean(solve_seconds),median(solve_seconds));
end
end
