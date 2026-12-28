function rec = traj_fill(rec, t_old, t_new, V, regime)
%TRAJ_FILL Writes the state V on the grid points of the interval [t_old, t_new).
%
%   Input:
%   rec     struct from traj_init (t, X, regime, k = next grid point to write)
%   t_old   (1 x 1) start of the interval (not used, rec.k already says where to start)
%   t_new   (1 x 1) end of the interval, Inf to fill the rest of the grid
%   V       (n x 1) state during the whole interval
%   regime  (n x 1) logical, true = discrete (only if rec records the regime)
%
%   Output:
%   rec     same struct with the new grid points written and k moved on
%
%   It must be called before applying a jump.
arguments
    rec    (1,1) struct
    t_old  (1,1) double
    t_new  (1,1) double
    V      (:,1) double
    regime (:,1) logical = false(0, 1)
end

K = numel(rec.t);
k = rec.k;   % first grid point still to write
% (one interval can cover more than one grid point)
while k <= K && rec.t(k) < t_new
    rec.X(:, k) = V;
    if ~isempty(rec.regime)
        rec.regime(:, k) = regime;
    end
    k = k + 1;
end
rec.k = k;
end
