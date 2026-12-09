function genReference(cs)
%% genReference  Reference fields on x_fine for the test and extrapolation sets (W2-D step 4; T2 in W3-B item 4) and the
%  production-vs-reference QoI error on the same samples.  T1: p=5, 448 el.  T2: p=5, 512 uniform el (+ x_a, x_b, contact length).
if nargin < 1, cs = 'T1'; end
if batchStartupOptionUsed, set(0,'DefaultFigureVisible','off'); end
setupPaths;
[ops, ~, ~, prm, sha] = beamio.prodOps(cs); %#ok<ASGLU>
opsR = beamio.refOps(cs);
fprintf('reference: p=%d, %d elements\n', opsR.p, opsR.nel);
names = {'test', 'extrap'}; R = {};
for i = 1:2
    d = load(fullfile(beamio.dataDir('v2'), sprintf('ds_%s_%s_v2.mat', cs, names{i})));
    MU = d.MU; N = size(MU, 1); nx = numel(opsR.x_fine);
    W = zeros(N, nx); TH = W; M = W; V = W; time_s = zeros(N, 1);
    if strcmp(cs, 'T2')
        S = timo.solveSetT2(opsR, MU); Qoi = S.Qoi; time_s = S.time_s; chi_ref = S.chi; iters_ref = S.iters; conv_ref = S.conv; %#ok<NASGU>
        osr = timo.prepT2(opsR);
        for k = 1:N
            F = timo.fieldsFine(osr, S.P(k, :)', timo.section(MU(k, :), 'T2'));
            W(k, :) = F.w'; TH(k, :) = F.th'; M(k, :) = F.M'; V(k, :) = F.V';
        end
        x_a = Qoi(:, 9); x_b = Qoi(:, 10); %#ok<NASGU>
        cols = [1 3 4 5 6]; pcols = [2 8 9 10];
    else
        [TR, freeR] = timo.bc(opsR, 'T1'); Qoi = zeros(N, 7);
        for k = 1:N
            t = tic; sec = timo.section(MU(k, :)); sol = timo.solve(opsR, sec, 'T1', TR, freeR);
            [q, F] = timo.qoi(opsR, sol); time_s(k) = toc(t);
            W(k, :) = F.w'; TH(k, :) = F.th'; M(k, :) = F.M'; V(k, :) = F.V'; Qoi(k, :) = q;
        end
        cols = [1 3:7]; pcols = 2;
    end
    x_fine = opsR.x_fine; %#ok<NASGU>
    meta = beamio.meta(prm, sha, 'genReference.m', opsR, cs, struct('split', names{i}, 'reference', 'p5_refined', 'n_ref_el', opsR.nel)); %#ok<NASGU>
    if strcmp(cs, 'T2'), qoi_names = jsonencode(timo.qoiNamesT2()); else, qoi_names = jsonencode(timo.qoiNames()); end %#ok<NASGU>
    fn = fullfile(beamio.dataDir('v2'), sprintf('ref_%s_%s_v2.mat', cs, names{i}));
    save(fn, 'meta', 'MU', 'x_fine', 'W', 'TH', 'M', 'V', 'Qoi', 'qoi_names', 'time_s', '-v7');
    if strcmp(cs, 'T2'), save(fn, 'x_a', 'x_b', 'chi_ref', 'iters_ref', 'conv_ref', '-append'); end
    rel = abs(d.Qoi(:, cols) - Qoi(:, cols))./abs(Qoi(:, cols)); pos = abs(d.Qoi(:, pcols) - Qoi(:, pcols));
    fprintf('%s: production vs reference QoI rel error: median %.1e, max %.1e (per-QoI max %s); position/contact abs max %s; ref median time %.1f ms\n', ...
        names{i}, median(rel(:)), max(rel(:)), mat2str(max(rel), 2), mat2str(max(pos, [], 1), 2), 1e3*median(time_s));
    if strcmp(cs, 'T2'), fprintf('   reference: conv %d/%d, n_segments~=1: %d\n', sum(conv_ref), N, sum(Qoi(:, 11) ~= 1)); end
    if i == 1
        R = util.addCheck(R, 'production vs reference, 200 test samples: max rel QoI error (1e-4)', max(rel(:)), 1e-4);
    else
        R = util.addCheck(R, 'production vs reference, 50 extrapolation samples: max rel QoI error (reported; tol 1e-3)', max(rel(:)), 1e-3);
    end
end
util.printChecks(R, ['Reference vs production ' cs]);
end
