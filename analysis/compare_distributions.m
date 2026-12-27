function r = compare_distributions(a, b)
%COMPARE_DISTRIBUTIONS Compare two empirical samples (KS, Wasserstein-1, extinction).
%   a   (N1 x 1) o (1 x N1) first sample (can contain NaN for non-extinction)
%   b   (N2 x 1) o (1 x N2) second sample (can contain NaN for non-extinction)
%
%   Output:
%   r   struct with fields:
%       .ks_stat      D statistic from Kolmogorov-Smirnov (KS) test
%       .ks_p         p-value of KS test
%       .ks_h         KS test hypothesis decision at 5% significance (true = different distributions)
%       .wasserstein1 Wasserstein-1 distance on valid values
%       .p_ext_a      a extinction estimated probability
%       .p_ext_b      b extinction estimated probability
%       .ext_diff     |p_ext_a - p_ext_b| difference
%       .ext_signed   p_ext_a - p_ext_b signed difference
%       .n_valid_a    number of a's finite observations
%       .n_valid_b    number of b's finite observations
arguments
    a double
    b double
end
a = a(:);
b = b(:);

p_ext_a = mean(~isnan(a));
p_ext_b = mean(~isnan(b));

% valid a & b values
a_val = a(isfinite(a));
b_val = b(isfinite(b));

r = struct();
r.p_ext_a    = p_ext_a;
r.p_ext_b    = p_ext_b;
r.ext_diff   = abs(p_ext_a - p_ext_b);
r.ext_signed = p_ext_a - p_ext_b;
r.n_valid_a  = numel(a_val);
r.n_valid_b  = numel(b_val);

if isempty(a_val) || isempty(b_val)
    r.ks_stat      = NaN;
    r.ks_p         = NaN;
    r.ks_h         = false;
    r.wasserstein1 = NaN;
    r.ks_D         = NaN;
    r.w1           = NaN;
    return;
end

[h, p, ks2stat] = kstest2(a_val, b_val);
r.ks_stat = ks2stat;
r.ks_p    = p;
r.ks_h    = logical(h);
r.ks_D    = ks2stat;

% Wasserstein-1 distance
z = sort([a_val; b_val]);
dz = diff(z);
if isempty(dz) || all(dz == 0)
    r.wasserstein1 = 0;
else
    z_mid = z(1:end-1);
    Fa = sum(a_val' <= z_mid, 2) / numel(a_val);
    Fb = sum(b_val' <= z_mid, 2) / numel(b_val);
    r.wasserstein1 = sum(abs(Fa - Fb) .* dz);
    r.w1 = r.wasserstein1;
end
end