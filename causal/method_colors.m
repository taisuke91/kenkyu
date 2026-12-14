function cols = method_colors(methods)
%
% Colors of the methods (rows of cols, RGB in [0,1]); the same colors as
% methodStyle in export_causal_results.m (change both together).
%
    tbl = {
        'Naive',        [120 120 120];
        'DiD',          [140  86  75];
        'DiDX',         [140  86  75];
        'DiDprobit',    [ 23 160 180];
        'DiDprobitX',   [ 23 160 180];
        'MCNNM',        [ 31  63 117];
        'MaxNorm',      [ 42 120 214];
        'TraceNorm',    [235 104  52];
        'MMGN',         [ 27 175 122];
        'MaxNorm_FE',   [ 42 120 214];
        'TraceNorm_FE', [235 104  52];
        'MMGN_FE',      [ 27 175 122];
        'EB1',          [237 161   0];
        'EB2',          [232 123 164];
        'EB3',          [148 103 189];
        'HR',           [128 128   0];
        'HRlin',        [128 128   0];
        'SC',           [178  34  34];
        'VT',           [178  34  34];
        'Oracle',       [ 11  11  11];
        'Truth',        [ 11  11  11]};
    J = numel(methods);
    cols = zeros(J,3);
    other = lines(max(J,1));
    for j=1:J
        i = find(strcmp(tbl(:,1),methods{j}),1);
        if isempty(i)
            cols(j,:) = other(j,:);
        else
            cols(j,:) = tbl{i,2}/255;
        end
    end
end
