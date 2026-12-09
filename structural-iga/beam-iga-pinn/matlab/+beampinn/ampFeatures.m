function X = ampFeatures(mu)
X = [ones(size(mu,1),1), mu(:,1), log10(mu(:,2)), log10(mu(:,3)), mu(:,4)];
end
