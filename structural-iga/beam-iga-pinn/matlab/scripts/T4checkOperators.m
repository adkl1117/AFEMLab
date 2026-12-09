function T4checkOperators()
c = twist.context(); dest = fullfile(c.beam,'data','v3_elem','T4');
op = twist.exportOperators(c);
save(fullfile(dest,'operators.mat'),'-struct','op','-v7');
op = load(fullfile(dest,'operators.mat'));
rng(42020,'twister'); mu = rand(20,3).*[240 360 .09]+[0 0 .01];
errors = zeros(20,2);
for i = 1:20
    wind = struct('type','wind','theta',mu(i,2),'U_ref',c.Uref,'z0',mu(i,3));
    design.psi = mu(i,1);
    ref = twist.solveReference(c.prm,c.E,c.nu,c.pU,c.nel,wind,design);
    [K,F] = twist.assembleOperators(op,c.prm,mu(i,:));
    errors(i,:) = [norm(K-ref.K,'fro')/norm(ref.K,'fro') norm(F-ref.F)/norm(ref.F)];
    fprintf('%02d K %.17g F %.17g %s\n',i,errors(i,1),errors(i,2),string(all(errors(i,:)<=1e-12)));
end
meta = twist.metadata(c,'T4checkOperators',struct('seed',42020,'tolerance',1e-12, ...
    'errors_columns',{{'K_fro_relative','F_2norm_relative'}},'reference','exact group solver copy exposing K and F'));
save(fullfile(dest,'operator_check.mat'),'mu','errors','meta','-v7');
fprintf('MAX K %.17g F %.17g; nDOF %d\n',max(errors(:,1)),max(errors(:,2)),op.nDOF);
assert(all(isfinite(errors(:))) && all(errors(:)<=1e-12),'Operator check FAILED');
fprintf('T4checkOperators PASS\n');
end
