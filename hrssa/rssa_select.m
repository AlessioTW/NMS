function [k, acc, nrej] = rssa_select(model, t, x, aLo, aHi, idx, s)
%RSSA_SELECT Selects candidate reaction k and applies RSSA acceptance test.
%
%   Input:
%   model   struct from make_model
%   t       (1 x 1) current time
%   x       (n x 1) current state
%   aLo     (m x 1) propensities lower bound
%   aHi     (m x 1) propensities upper bound
%   idx     vector of reaction indices for stochastic selection (optional, default 1:m, in HRSSA are the slow reactions)
%   s       RandStream object for reproducible random numbers
%
%   Output:
%   k       (1 x 1) selected candidate reaction index (0 if sum(aHi) == 0)
%   acc     (1 x 1) logical, true if candidate reaction k is accepted
arguments
    model (1,1) struct
    t     (1,1) double
    x     (:,1) double {mustBeNonnegative}
    aLo   (:,1) double {mustBeNonnegative}
    aHi   (:,1) double {mustBeNonnegative}
    idx   (:,1) double = []
    s     (1,1) RandStream = RandStream.getGlobalStream()
end

if isempty(idx)
    idx = (1:numel(aHi))';
end

aHi_sub = aHi(idx);
aHi0 = sum(aHi_sub); %calculate correct aHi0 from idx parameter

if aHi0 <= 0 % no reaction can happen
    k = 0;
    acc = false;
    nrej = 0;
    return;
end

cum_aHi = cumsum(aHi_sub); % calculate cumulative sum of aHi
target = rand(s) * aHi0;
pos = find(cum_aHi >= target, 1, 'first'); % find reaction candidate
k = idx(pos);

u = rand(s) * aHi(k);

if u <= aLo(k) % fast acceptance
    acc = true;
    return;
end

% otherwise, slow acceptance

a_true = model.lambda(t, x, model.p);
if u <= a_true(k)
    acc = true;
else
    acc = false;
end
end