function br = refineBreaks(br, m)
%% iga.refineBreaks  Bisect every element m times (element count x 2^m).
for k = 1:m
    br = sort([br, (br(1:end-1) + br(2:end))/2]);
end
end
