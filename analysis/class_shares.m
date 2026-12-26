function [P, ci, counts] = class_shares(S)
%CLASS_SHARES Share of runs that die out early, fade out or stay endemic.
%
%   Input:
%   S       (1 x nrun) struct array from run_ensemble with summary_stats_sirs
%
%   Output:
%   P       (1 x 3) share of 'early', 'fadeout' and 'endemic' runs
%   ci      (1 x 3) half-width of the 95% interval (normal approximation)
%   counts  (1 x 3) number of runs in each class
arguments
    S (1,:) struct
end

classes = {'early', 'fadeout', 'endemic'};
counts = zeros(1, 3);
for c = 1:3
    counts(c) = sum(strcmp({S.outcome}, classes{c}));
end
n = numel(S);
P = counts / n;
ci = 1.96 * sqrt(P .* (1 - P) / n);
end
