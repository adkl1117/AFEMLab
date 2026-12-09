function tests = test_T0
% Runs scripts/runT0.m and asserts that every check in it passed (the tolerances live in the script).
tests = functiontests(localfunctions);
end
function testAllT0ChecksPass(tc)
setupPaths; addpath(fullfile(fileparts(mfilename('fullpath')), '..', 'scripts'));
evalc('runT0');
d = load(fullfile(beamio.resultsDir(), 'T0_checks.mat'));
ok = [d.R{:, 4}];
tc.verifyTrue(all(ok), sprintf('%d of %d T0 checks failed', sum(~ok), numel(ok)));
end
