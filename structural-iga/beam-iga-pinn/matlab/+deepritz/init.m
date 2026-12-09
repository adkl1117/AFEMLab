function m = init(b, features, seed)
%% init  Double-precision T1 network and the scheme E amplitude map.
arguments
    b struct
    features (1,:) char {mustBeMember(features, {'none','bl'})}
    seed (1,1) double {mustBeInteger,mustBeNonnegative}
end
cfg = b.prm.iga_pinn.net;
nin = 5 + 4*strcmp(features,'bl');
sizes = [nin, repmat(cfg.width,1,cfg.depth), 2];
beamDir = fileparts(fileparts(fileparts(mfilename('fullpath'))));
fit = jsondecode(fileread(fullfile(beamDir,'results','amp_fit_T1.json')));
m.b = b;
m.p = struct('amp','fit','coef',fit.coef.E(:),'features',features);
m.net = pinn.mlpInit(sizes,cfg.last_layer_init_std,RandStream('mt19937ar','Seed',seed));
end
