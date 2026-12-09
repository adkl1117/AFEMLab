function e = energyError(d, mu, P, Pref)
%% twistpinn.energyError  ||P-Pref||_K / ||Pref||_K per sample
s = weakform.fields(d, mu);  D = P - Pref;
e = sqrt(max(sum(weakform.applyK(d,s,D).*D,2)./sum(weakform.applyK(d,s,Pref).*Pref,2), 0));
end
