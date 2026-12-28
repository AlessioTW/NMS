function T = time_simulator(simfun, model, opts, nrep)
%TIME_SIMULATOR Mean CPU time of a simulator over nrep runs.
%
%   Input:
%   simfun  function handle of a simulator
%   model   struct from make_model
%   opts    options of simfun (seed is set here)
%   nrep    (1 x 1) number of timed runs
%
%   Output:
%   T       struct with
%             mean     mean of info.cpu in seconds (as the authors' Figure_7b.m)
%             ci       half-width of the 95% interval of the mean, 1.96*std/sqrt(nrep)
%             cpu      (1 x nrep) cpu time of each run
arguments
    simfun (1,1) function_handle
    model  (1,1) struct
    opts   (1,1) struct
    nrep   (1,1) double
end

% first run without timing, it also loads the code
o = opts;
o.seed = 0;
simfun(model, o);

cpu = zeros(1, nrep);
for r = 1:nrep
    o.seed = r;
    [~, info] = simfun(model, o);
    cpu(r) = info.cpu;   % (time measured inside the simulator)
end

T = struct('mean', mean(cpu), 'ci', 1.96 * std(cpu) / sqrt(nrep), 'cpu', cpu);
end
