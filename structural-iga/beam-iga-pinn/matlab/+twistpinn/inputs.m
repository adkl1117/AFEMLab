function x = inputs(mu)
%% twistpinn.inputs  Normalised network inputs (periodic in the wind direction)
x = [mu(:,1)/120 - 1, cosd(mu(:,2)), sind(mu(:,2)), (mu(:,3) - 0.055)/0.045];
end
