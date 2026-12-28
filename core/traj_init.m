function rec = traj_init(tout, n, has_regime)
%TRAJ_INIT prepares the grid where a simulator records the state.
%
%   Input:
%   tout        (1 x K) recording times
%   n           (1 x 1) number of species
%   has_regime  (1 x 1) logical, true to record also which species are discrete
%
%   Output:
%   rec         struct with t (1 x K), X (n x K), regime (n x K logical or []) and
%               k (next grid point to write)
arguments
    tout       (1,:) double
    n          (1,1) double
    has_regime (1,1) logical
end

rec.t = tout;
rec.X = nan(n, numel(tout));   % NaN until a simulator writes there
if has_regime
    rec.regime = false(n, numel(tout));   % true = discrete at that time
else
    rec.regime = [];
end
rec.k = 1;
end
