%% T4pinnTest  Run tests/test_twistpinn and fail loudly
here = fileparts(mfilename('fullpath'));
addpath(fileparts(here), fullfile(fileparts(here),'tests'));
nBad = test_twistpinn();
assert(nBad == 0, '%d checks failed or skipped', nBad);
disp('T4pinnTest PASS');
