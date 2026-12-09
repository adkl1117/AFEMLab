function x = normalize(b, mu)
%% beampinn.normalize  (r, log10 phi, log10 k, a | xi_c) -> [-1,1]
R = beamio.paramRanges(b.prm, b.cs);
u = [mu(:,1), log10(mu(:,2)), log10(mu(:,3)), mu(:,4)];
R(2:3,1:2) = log10(R(2:3,1:2));
x = 2*(u - R(:,1)')./(R(:,2) - R(:,1))' - 1;
end
