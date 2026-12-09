function tests = test_locking
% Runs scripts/runLocking.m and asserts that every check in it passed.
tests = functiontests(localfunctions);
end
function testLockingScan(tc)
setupPaths; addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'scripts'));
evalc('runLocking');
d = load(fullfile(beamio.resultsDir(), 'locking.mat'));
ok = [d.R{:, 4}];
tc.verifyTrue(all(ok), sprintf('%d of %d locking checks failed', sum(~ok), numel(ok)));
% mixed order does not lock: error varies by less than 2x over L/h = 5..1e4 for p = 2, 3
tc.verifyLessThan(max(d.Em(1, :, 1))/min(d.Em(1, :, 1)), 2);
end
