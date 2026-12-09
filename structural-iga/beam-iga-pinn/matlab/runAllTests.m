function runAllTests()
%% runAllTests  Run every check of this code base and print a summary.
% Usage (from any folder):  run('<repo>/structural-iga/beam-iga-pinn/matlab/runAllTests.m')
% Requires cane, see README.md (Requirements).
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here,'tests'), fullfile(here,'scripts'));
setupPaths();
checks = {'test_basis','test_T0','test_elem','test_locking', ...
          'test_beampinn','test_deepritz','test_twistpinn','T4pinnTest'};
ok = false(size(checks));  msg = cell(size(checks));
for i = 1:numel(checks)
    fprintf('\n===== %s =====\n', checks{i});
    try
        out = runOne(checks{i});
        ok(i) = out;  msg{i} = '';
    catch ME
        msg{i} = ME.message;  fprintf('ERROR %s\n', ME.message);
    end
end
fprintf('\n===== summary =====\n');
for i = 1:numel(checks)
    s = {'FAIL','PASS'};  fprintf('%-14s %s %s\n', checks{i}, s{ok(i)+1}, msg{i});
end
if ~all(ok), error('runAllTests:failed', '%d of %d checks failed.', nnz(~ok), numel(ok)); end
end

function ok = runOne(name)
% Function-based tests (functiontests) return a Test array; function checks return a
% failure count or error on failure; script checks (T4pinnTest) error on failure.
try
    n = nargout(name);
catch                                   % a script has no nargout
    n = -1;
end
if n == -1
    run(which(name));  r = 0;
elseif n >= 1
    r = feval(name);
else
    feval(name);  r = 0;
end
if isa(r, 'matlab.unittest.TestResult') || isa(r, 'matlab.unittest.Test')
    if isa(r, 'matlab.unittest.Test'), r = run(r); end
    ok = all([r.Passed]);
else
    ok = isempty(r) || (isnumeric(r) && all(r == 0));
end
end
