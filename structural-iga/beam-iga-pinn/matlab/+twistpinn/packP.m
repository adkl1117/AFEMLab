function P = packP(t)
%% twistpinn.packP  Dataset control values -> rows [u (cpt by cpt), rot (cpt by cpt)]
n = size(t.mu,1);  P = [];
for i = n:-1:1
    u = squeeze(t.dU(i,:,:));  r = squeeze(t.dR(i,:,:));
    P(i,:) = [reshape(u',1,[]) reshape(r',1,[])];
end
end
