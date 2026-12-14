function out = getLatestRunFromSDI()
% GETLATESTRUNFROMSDI Logged signals of the latest run, from the Simulation
%   Data Inspector. In Monitor & Tune (External mode) the logged signals
%   are streamed to the Simulation Data Inspector; this returns them as
%   out.logsout (a Simulink.SimulationData.Dataset), like sim() would.
ids = Simulink.sdi.getAllRunIDs;
if isempty(ids)
    error('No runs in the Simulation Data Inspector.');
end
r = Simulink.sdi.getRun(ids(end));
out.logsout = export(r);
out.runName = r.Name;
fprintf('Exported SDI run "%s" with %d signals.\n', r.Name, out.logsout.numElements);
end
