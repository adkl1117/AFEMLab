function printChecks(R, title)
% Print a check table (rows {name, value, tol, ok, sym}) as markdown.
fprintf('\n### %s\n\n| check | value | tol | result |\n|---|---|---|---|\n', title);
for i = 1:size(R, 1)
    fprintf('| %s | %.3e | %s %.1e | %s |\n', R{i,1}, R{i,2}, R{i,5}, R{i,3}, util.passStr(R{i,4}));
end
fprintf('\n%d/%d passed\n', sum([R{:,4}]), size(R, 1));
end
