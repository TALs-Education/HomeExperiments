function createMotorControlLibrary()
% CREATEMOTORCONTROLLIBRARY Builds MotorControlBlocks.slx (Uno R4 Minima).
%   Motor Driver (DRV8838), Motor Encoder (output-shaft rad/s and rad),
%   PWM (high resolution), Analog Input, and unit converters
%   (rad -> deg, rad/s -> RPM, deg -> rad). Safe to re-run; it rebuilds the
%   library.

libName = 'MotorControlBlocks';
libDir  = fileparts(mfilename('fullpath'));
libFile = fullfile(libDir, [libName '.slx']);

if bdIsLoaded(libName)
    close_system(libName, 0);
end
if isfile(libFile)
    delete(libFile);
end

new_system(libName, 'Library');

sysBlocks = {
    'Motor Driver',  'MCMotorDriver',  [ 60  40 250 120]
    'Motor Encoder', 'MCMotorEncoder', [320  40 510 120]
    'PWM',           'MCPWM',          [ 60 170 250 250]
    'Analog Input',  'MCAnalogInput',  [320 170 510 250]
    'ToF VL53L4CX',  'MCToF',          [580  40 770 120]
    'Valid Value Hold', 'MCValidHold', [580 170 700 230]
    'CPU Load',      'MCCPULoad',      [780  40 940 110]
    'Timing Pin',    'MCTimingPin',    [780 170 940 230]
    };
for k = 1:size(sysBlocks, 1)
    add_block('simulink/User-Defined Functions/MATLAB System', ...
        [libName '/' sysBlocks{k, 1}], 'System', sysBlocks{k, 2}, 'Position', sysBlocks{k, 3});
end
set_param([libName '/ToF VL53L4CX'], 'SampleTime', '1/30');   % 30 Hz default
set_param([libName '/CPU Load'], 'Priority', '10000');          % run last in the step
% The Motor Encoder has a few advanced options (TimeStamps, RaiseEdgePriority, OutputEdgeTime)
% that are not shown in its dialog.

% Unit converters: masked subsystems with a single gain
conv = {
    'rad to deg',   '180/pi', 'rad', 'deg',   [ 60 300 160 340], '\times180/\pi'
    'rad//s to RPM', '30/pi', 'rad/s', 'RPM', [200 300 300 340], '\times30/\pi'
    'deg to rad',   'pi/180', 'deg', 'rad',   [340 300 440 340], '\times\pi/180'
    };
for k = 1:size(conv, 1)
    blk = [libName '/' conv{k, 1}];
    add_block('built-in/Subsystem', blk, 'Position', conv{k, 5});
    inName  = strrep(conv{k, 3}, '/', '_');   % port names can't contain '/'
    outName = strrep(conv{k, 4}, '/', '_');
    add_block('built-in/Inport',  [blk '/' inName], 'Position', [20 33 50 47]);
    add_block('built-in/Gain',    [blk '/Gain'], 'Gain', conv{k, 2}, 'Position', [100 25 160 55]);
    add_block('built-in/Outport', [blk '/' outName], 'Position', [210 33 240 47]);
    add_line(blk, [inName '/1'], 'Gain/1');
    add_line(blk, 'Gain/1', [outName '/1']);
    title = strrep(conv{k, 1}, '//', '/');
    m = Simulink.Mask.create(blk);
    m.Type = title;
    m.Description = sprintf('Unit conversion: %s, gain %s.', strrep(title, ' to ', ' -> '), conv{k, 2});
    m.Display = [sprintf('disp(''%s'', ''texmode'', ''on'');', conv{k, 6}) newline ...
        sprintf('port_label(''input'', 1, ''%s'');', conv{k, 3}) newline ...
        sprintf('port_label(''output'', 1, ''%s'');', conv{k, 4})];
end

set_param(libName, 'EnableLBRepository', 'on');
save_system(libName, libFile);
close_system(libName, 0);
fprintf('Created %s\n', libFile);
end
