function ds = dataset(cs, split)
%% beampinn.dataset  Element-wise dataset (data/v3_elem), e.g. 'val', 'test', 'train_N50'
ds = load(fullfile(beamio.dataDir('v3_elem'), sprintf('ds_%s_%s_v2.mat',cs,split)));
end
