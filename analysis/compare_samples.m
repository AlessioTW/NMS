function r = compare_samples(x, y)
%COMPARE_SAMPLES Distance between two samples: KS test and Wasserstein-1.
%
%   Input:
%   x       (1 x a) values of the first method, one per run
%   y       (1 x b) values of the second method
%   Output:
%   r       struct with
%             mean    (1 x 2) means
%             std     (1 x 2) standard deviations
%             ks_p    p-value of the two-sample Kolmogorov-Smirnov test
%             ks_D    largest distance between the two empirical distribution functions
%             w1      Wasserstein-1 distance
arguments
    x (:,1) double
    y (:,1) double
end

r.mean = [mean(x), mean(y)];
r.std = [std(x), std(y)];
[~, r.ks_p, r.ks_D] = kstest2(x, y);

% Wasserstein-1 = area between the two empirical distribution functions
z = sort([x; y]);
Fx = sum(x <= z', 1) / numel(x); % ECDF of x at every point of z
Fy = sum(y <= z', 1) / numel(y);
% (we sum the rectangles between the two curves)
r.w1 = sum(abs(Fx(1:end-1) - Fy(1:end-1)) .* diff(z)');
end
