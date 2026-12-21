function build_ToFTest_R4()
% BUILD_TOFTEST_R4 Creates MotorControl_ToFTest_R4.slx (time-of-flight sensor test).
%
%   30 Hz (Ts = 1/30 s), external mode (Hardware > Monitor & Tune), 30 s run.
%   ToF VL53L4CX -> Valid Value Hold:
%     check    1 = correct reading, 0 = incorrect
%     distance last correct distance [mm] (clean signal)

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'MotorControlBlocks'));
lib = 'MotorControlBlocks';
load_system(lib);

mdl = 'MotorControl_ToFTest_R4';
if bdIsLoaded(mdl), close_system(mdl, 0); end
f = fullfile(root, [mdl '.slx']);
if isfile(f), delete(f); end
new_system(mdl);
open_system(mdl);

set_param(mdl, 'HardwareBoard', 'Arduino Uno R4 Minima');
set_param(mdl, 'SolverType', 'Fixed-step', 'Solver', 'FixedStepDiscrete', ...
    'FixedStep', '1/30', 'StopTime', '30', 'SimulationMode', 'external');
set_param(mdl, 'PreLoadFcn', sprintf(['%% MotorControl blocks (System objects) are in MotorControlBlocks\n' ...
    'if ~exist(''MCToF'', ''class'')\n' ...
    '    addpath(fullfile(fileparts(get_param(bdroot, ''FileName'')), ''MotorControlBlocks''));\n' ...
    'end\n']));

% ---- sensor -> filter
add_block([lib '/ToF VL53L4CX'], [mdl '/ToF VL53L4CX'], 'Position', [60 100 240 190], ...
    'SampleTime', '-1');
add_block([lib '/Valid Value Hold'], [mdl '/Valid Value Hold'], 'Position', [320 100 450 160], ...
    'ValidStatus', '0', 'MinValue', '0', 'MaxValue', '2000', 'InitialValue', '0');
add_line(mdl, 'ToF VL53L4CX/1', 'Valid Value Hold/1');
add_line(mdl, 'ToF VL53L4CX/2', 'Valid Value Hold/2');
add_block('simulink/Sinks/Terminator', [mdl '/Terminator'], 'Position', [290 168 305 182]);
add_line(mdl, 'ToF VL53L4CX/3', 'Terminator/1');

% ---- clean outputs: check and held distance
add_block('simulink/Sinks/Display', [mdl '/Check'],       'Position', [560 60 650 90]);
add_block('simulink/Sinks/Display', [mdl '/Distance mm'], 'Position', [560 180 650 210]);
add_block('simulink/Sinks/Scope',   [mdl '/Check and distance'], 'NumInputPorts', '2', ...
    'Position', [560 105 600 165]);
add_line(mdl, 'Valid Value Hold/1', 'Check/1', 'autorouting', 'on');
add_line(mdl, 'Valid Value Hold/1', 'Check and distance/1', 'autorouting', 'on');
add_line(mdl, 'Valid Value Hold/2', 'Check and distance/2', 'autorouting', 'on');
add_line(mdl, 'Valid Value Hold/2', 'Distance mm/1', 'autorouting', 'on');

% ---- logging (logsout)
ph = get_param([mdl '/Valid Value Hold'], 'PortHandles');
set_param(ph.Outport(1), 'Name', 'check', 'DataLogging', 'on');
set_param(ph.Outport(2), 'Name', 'distance_mm', 'DataLogging', 'on');

note = Simulink.Annotation(mdl, sprintf(['MotorControl R4 ToF test (VL53L4CX), 30 Hz (Ts = 1/30 s), 30 s run. Run: Hardware > Monitor & Tune.\n' ...
    'Valid Value Hold: check = 1 for a correct reading (status 0, 0..2000 mm), distance = last correct reading.']));
note.Position = [60 0 700 40];
note.HorizontalAlignment = 'left';

set_param(mdl, 'ZoomFactor', 'FitSystem');
save_system(mdl, f);
fprintf('Created %s\n', f);
end
