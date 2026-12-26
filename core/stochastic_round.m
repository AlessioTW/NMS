function x = stochastic_round(x, s)
%STOCHASTIC_ROUND Rounds every value down or up at random, keeping the mean.
%
%   Input:
%   x       values to round (any size)
%   s       RandStream for reproducible random numbers

%   Output:
%   x       same size, integers: v becomes floor(v) + 1 with probability v - floor(v),
%           otherwise floor(v)
%
%   hrssa_simulate uses it when a species becomes discrete. It is the same rule as the
%   type 3 switch of JSF.
arguments
    x double
    s (1,1) RandStream
end

lo = floor(x);
frac = x - lo; % part after the decimal point, in [0, 1)
% for example 3.7 becomes 4 with probability 0.7
x = lo + (rand(s, size(x)) < frac); % up with probability frac
end
