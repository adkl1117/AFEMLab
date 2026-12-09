function MU = checkPointsT2()
%% beamio.checkPointsT2  25 check points of the W3 brief: 24 corners (r, phi, k, xi_c) plus the centre point.
r = [0.4 1]; ph = [1e-3 0.16]; k = [1e3 1e5]; xc = [0.2 0.5 0.8];
MU = zeros(24, 4); n = 0;
for a = r
    for b = ph
        for c = k
            for d = xc
                n = n + 1; MU(n, :) = [a b c d];
            end
        end
    end
end
MU = [MU; 0.7 0.01265 1e4 0.5];
end
