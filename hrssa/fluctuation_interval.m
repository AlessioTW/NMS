function [lo, hi] = fluctuation_interval(x, delta)
%FLUCTUATION_INTERVAL Calculates [lo, hi] fluctuation interval around state x for RSSA & HRSSA.
%
%   Input:
%   x       (n x 1) current state
%   delta   (1 x 1) interval breadth
%
%   Output:
%   lo      (n x 1) lower bound (>= 0)
%   hi      (n x 1) higher bound
arguments
    x (:,1) double {mustBeNonnegative}
    % state vector, exactly 1 column, nonNegative

    delta (1,1) double {mustBeNonnegative, mustBeLessThan(delta, 1)}
    % exactly 1 column and 1 row, nonNegative, delta must be < 1 (otherwise
    % for lower limit we would get negative numbers, no sense)

end

lo = floor((1 - delta) .* x);
hi = ceil((1 + delta) .* x);

% using local indexing
small = (x < 25);
lo(small) = max(0, floor(x(small) - 5));
hi(small) = ceil(x(small) + 5);
%only where small

end
