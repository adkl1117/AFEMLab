function R = residualBatch(d, s, P)
%% weakform.residualBatch  Same residual as weakform.residual, rows = samples
R = weakform.applyK(d, s, P) - weakform.loadVector(d, s);
end
