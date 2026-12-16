function [aLo, aHi] = propensity_bounds(model, t, lo, hi, idx)
%PROPENSITY_BOUNDS Calculates lower and upper bound of propensities in [lo, hi].
%
%   Input:
%   model   struct from make_model
%   t       (1 x 1) current time
%   lo      (n x 1) fluctuation lower limit interval
%   hi      (n x 1) fluctuation upper limit interval
%   idx     vector of reaction indices to evaluate (optional, default 1:m)
%
%   Output:
%   aLo     (m x 1) propensities lower bound
%   aHi     (m x 1) propensities upper bound
arguments
    model (1,1) struct
    t     (1,1) double
    lo    (:,1) double {mustBeNonnegative}
    hi    (:,1) double {mustBeNonnegative}
    idx   (:,1) double = []
end

m = size(model.depends, 1); % get number of reactions (rows) from model.depends
if isempty(idx)
    idx = (1:m)';
end

aLo = zeros(m, 1); 
aHi = zeros(m, 1);
% creates a vector m x 1 for low and high 

for r = 1:numel(idx) % cycle along all reactions to be evaluated
    j = idx(r);
    deps = find(model.depends(j, :));
    % returns indexes of species that influence reaction j

    verts = lo'; % transpose lo vector, start with one vertex where all species have lo value
    for k = 1:numel(deps)
        s = deps(k); 
        % from the index k (1..n), we get the right index 
        % for modifying vectors verts_lo & verts_hi
        
        verts_lo = verts; %default value
        verts_hi = verts; %default value
        
        verts_lo(:, s) = lo(s); 
        verts_hi(:, s) = hi(s);
        % use index s to get values from
        
        verts = [verts_lo; verts_hi];
    end

    % now in verts we have all vertexes of low and high values of all
    % species that influences current reaction

    min_val = inf;
    max_val = -inf;
    for v = 1:size(verts, 1) % cycle over all vertexes
        x_vert = verts(v, :)'; % re transpose vector to get column vector
        
        a_val = model.lambda(t, x_vert, model.p);
        % calculate propensity value from the model

        % save into a variable max & min values
        if a_val(j) < min_val
            min_val = a_val(j);
        end
        if a_val(j) > max_val
            max_val = a_val(j);
        end
    end

    aLo(j) = min_val;
    aHi(j) = max_val;
end

% avoid possible errors with number rounding or aLo > aHi
aLo = max(0, aLo);
aHi = max(aLo, aHi);
end