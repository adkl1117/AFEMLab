function s = amplitude(b, mu, kind, coef)
%% beampinn.amplitude  's' plan scale, 'fit' log-linear correction, 'none' = 1
if strcmp(kind,'none'), s = ones(size(mu,1),1);  return; end
k = mu(:,3);
if strcmp(b.cs,'T2'), s = 0.05*sqrt(pi)*(k/4).^0.25./(2*k); else, s = 1./(185 + k); end
if strcmp(kind,'fit'), s = s.*exp(beampinn.ampFeatures(mu)*coef(:)); end
end
