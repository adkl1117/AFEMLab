function e = energyNormError(b, mu, P, Pref)
%% beampinn.energyNormError  sqrt((Pi(P)-Pi*)/(-Pi*)), as iga_pinn/evaluate.py
f = beampinn.fields(b,mu);
[~,~,E] = beampinn.residualBatch(b,f,P);  [~,~,H] = beampinn.residualBatch(b,f,Pref);
e = sqrt(max(E - H,0)./(-H));
end
