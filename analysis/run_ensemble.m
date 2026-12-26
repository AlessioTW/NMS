function S = run_ensemble(simfun, model, opts, nrun, seed0, statfun)
%RUN_ENSEMBLE Runs nrun simulations in parallel and keeps only the statistics of each run.
%
%   Input:
%   simfun  function handle of a simulator, e.g. @ssa_direct
%   model   struct from make_model
%   opts    options of simfun (seed is set here)
%   nrun    (1 x 1) number of runs
%   seed0   (1 x 1) seed of the first run, run i uses seed0 + i - 1
%   statfun function handle @(traj, info) -> struct with the statistics of one run
%
%   Output:
%   S       (1 x nrun) struct array, one element per run
arguments
    simfun  (1,1) function_handle
    model   (1,1) struct
    opts    (1,1) struct
    nrun    (1,1) double
    seed0   (1,1) double
    statfun (1,1) function_handle
end

out = cell(1, nrun);
parfor i = 1:nrun
    o = opts;
    o.seed = seed0 + i - 1;   % one seed for each run (we can repeat any of them)
    [traj, info] = simfun(model, o);
    out{i} = statfun(traj, info);
end
S = [out{:}];   % from a cell of structs to one struct array
end
