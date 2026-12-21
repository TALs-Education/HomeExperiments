function build_StudentTest_R4()
% BUILD_STUDENTTEST_R4 Creates MotorControl_StudentTest_R4.slx.
%
%   Student hardware test for the MotorControl shield on the Uno R4 Minima,
%   500 Hz (Ts = 2 ms), run with Hardware > Monitor & Tune (external mode):
%
%   Command:  potentiometer, analog read of A0 converted to volts (0-5 V,
%             12-bit, shown on "Pot V") -> motor voltage -5..+5 V
%             (centre = stop, small dead zone), or Stop (manual switch)
%   Motor:    Motor Driver (DRV8838) -> Motor Encoder -> rad/s, rad, deg
%   LEDs:     red  (D9)  = forward speed
%             blue (D11) = reverse speed
%             green(D10) = potentiometer position
%
%   Run time 30 s (Stop time). The motor stops at the end of the run, on Stop,
%   and when the PC / Simulink disconnects (Motor Driver block option).

root = fileparts(mfilename('fullpath'));
addpath(fullfile(root, 'MotorControlBlocks'));
lib = 'MotorControlBlocks';
load_system(lib);

mdl = 'MotorControl_StudentTest_R4';
if bdIsLoaded(mdl), close_system(mdl, 0); end
f = fullfile(root, [mdl '.slx']);
if isfile(f), delete(f); end
new_system(mdl);
open_system(mdl);   % visible layout (needed for annotations/areas)

% ---- hardware, solver, external mode
Ts = 0.002;                                       % 500 Hz
set_param(mdl, 'HardwareBoard', 'Arduino Uno R4 Minima');
set_param(mdl, 'SolverType', 'Fixed-step', 'Solver', 'FixedStepDiscrete', ...
    'FixedStep', num2str(Ts), 'StopTime', '30', 'SimulationMode', 'external');   % 30 s run, then the motor stops
set_param(mdl, 'PreLoadFcn', sprintf(['%% MotorControl blocks (System objects) are in MotorControlBlocks\n' ...
    'if ~exist(''MCMotorDriver'', ''class'')\n' ...
    '    addpath(fullfile(fileparts(get_param(bdroot, ''FileName'')), ''MotorControlBlocks''));\n' ...
    'end\n']));

% ================= Command: potentiometer -> motor voltage =================
add_block([lib '/Analog Input'], [mdl '/Potentiometer A0'], 'Position', [60 110 210 170], ...
    'Pin', 'A0', 'OutputType', 'Voltage', 'Resolution', '12 bits');
add_block('simulink/Math Operations/Bias', [mdl '/Centre'], 'Bias', '-2.5', ...
    'Position', [270 125 320 155]);
add_block('simulink/Math Operations/Gain', [mdl '/Scale to +-5 V'], 'Gain', '2', ...
    'Position', [360 125 410 155]);
add_block('simulink/Discontinuities/Dead Zone', [mdl '/Dead zone'], ...
    'LowerValue', '-0.2', 'UpperValue', '0.2', 'Position', [450 125 500 155]);
add_block('simulink/Sources/Constant', [mdl '/Stop'], 'Value', '0', ...
    'Position', [450 200 500 230]);
add_block('simulink/Signal Routing/Manual Switch', [mdl '/Pot or Stop'], ...
    'Position', [550 125 590 165]);
add_line(mdl, 'Potentiometer A0/1', 'Centre/1');
add_line(mdl, 'Centre/1', 'Scale to +-5 V/1');
add_line(mdl, 'Scale to +-5 V/1', 'Dead zone/1');
add_line(mdl, 'Dead zone/1', 'Pot or Stop/1');
add_line(mdl, 'Stop/1', 'Pot or Stop/2', 'autorouting', 'on');
add_block('simulink/Sinks/Display', [mdl '/Pot V'], 'Position', [270 75 360 105]);
add_line(mdl, 'Potentiometer A0/1', 'Pot V/1', 'autorouting', 'on');

% ================= Motor =================
add_block([lib '/Motor Driver'], [mdl '/Motor Driver'], 'Position', [650 115 830 175], ...
    'OutputVoltage', 'on');
add_line(mdl, 'Pot or Stop/1', 'Motor Driver/1');
add_block('simulink/Sinks/Display', [mdl '/Voltage V'], 'Position', [900 80 990 110]);
add_line(mdl, 'Motor Driver/1', 'Voltage V/1', 'autorouting', 'on');

add_block([lib '/Motor Encoder'], [mdl '/Motor Encoder'], 'Position', [650 290 830 360]);
add_block('simulink/Sinks/Display', [mdl '/Speed rad//s'], 'Position', [900 250 990 280]);
add_line(mdl, 'Motor Encoder/1', 'Speed rad//s/1', 'autorouting', 'on');
add_block([lib '/rad to deg'], [mdl '/rad to deg'], 'Position', [890 325 990 365]);
add_line(mdl, 'Motor Encoder/2', 'rad to deg/1', 'autorouting', 'on');
add_block('simulink/Sinks/Display', [mdl '/Angle deg'], 'Position', [1040 330 1130 360]);
add_line(mdl, 'rad to deg/1', 'Angle deg/1', 'autorouting', 'on');

% scopes: voltage + speed, angle
add_block('simulink/Sinks/Scope', [mdl '/Voltage and speed'], 'Position', [1120 150 1160 210], ...
    'NumInputPorts', '2');
add_line(mdl, 'Motor Driver/1', 'Voltage and speed/1', 'autorouting', 'on');
add_line(mdl, 'Motor Encoder/1', 'Voltage and speed/2', 'autorouting', 'on');
add_block('simulink/Sinks/Scope', [mdl '/Angle'], 'Position', [1180 325 1210 365]);
add_line(mdl, 'rad to deg/1', 'Angle/1', 'autorouting', 'on');

% ================= LEDs =================
vmax = '35';   % rad/s, about full speed at 5 V
add_block('simulink/Math Operations/Gain', [mdl '/fwd'], 'Gain', ['1/' vmax], ...
    'Position', [650 450 700 480]);
add_block('simulink/Math Operations/Gain', [mdl '/rev'], 'Gain', ['-1/' vmax], ...
    'Position', [650 530 700 560]);
add_block('simulink/Math Operations/Gain', [mdl '/pot'], 'Gain', '1/5', ...
    'Position', [650 610 700 640]);
add_block('simulink/Discontinuities/Saturation', [mdl '/0..1 fwd'], 'UpperLimit', '1', ...
    'LowerLimit', '0', 'Position', [740 450 790 480]);
add_block('simulink/Discontinuities/Saturation', [mdl '/0..1 rev'], 'UpperLimit', '1', ...
    'LowerLimit', '0', 'Position', [740 530 790 560]);
add_block([lib '/PWM'], [mdl '/Red LED D9'],   'Pin', '9',  'Position', [850 435 1010 495]);
add_block([lib '/PWM'], [mdl '/Blue LED D11'], 'Pin', '11', 'Position', [850 515 1010 575]);
add_block([lib '/PWM'], [mdl '/Green LED D10'], 'Pin', '10', 'Position', [850 595 1010 655]);
% LED inputs through Goto/From tags (no long wires across the model)
add_block('simulink/Signal Routing/Goto', [mdl '/Goto pot'], 'GotoTag', 'pot_V', ...
    'TagVisibility', 'local', 'Position', [130 200 190 220]);
add_line(mdl, 'Potentiometer A0/1', 'Goto pot/1', 'autorouting', 'on');
add_block('simulink/Signal Routing/Goto', [mdl '/Goto speed'], 'GotoTag', 'speed', ...
    'TagVisibility', 'local', 'Position', [860 370 920 390]);
add_line(mdl, 'Motor Encoder/1', 'Goto speed/1', 'autorouting', 'on');
add_block('simulink/Signal Routing/From', [mdl '/From speed fwd'], 'GotoTag', 'speed', ...
    'Position', [560 455 620 475]);
add_block('simulink/Signal Routing/From', [mdl '/From speed rev'], 'GotoTag', 'speed', ...
    'Position', [560 535 620 555]);
add_block('simulink/Signal Routing/From', [mdl '/From pot'], 'GotoTag', 'pot_V', ...
    'Position', [560 615 620 635]);
add_line(mdl, 'From speed fwd/1', 'fwd/1');
add_line(mdl, 'From speed rev/1', 'rev/1');
add_line(mdl, 'From pot/1', 'pot/1');
add_line(mdl, 'fwd/1', '0..1 fwd/1');
add_line(mdl, 'rev/1', '0..1 rev/1');
add_line(mdl, '0..1 fwd/1', 'Red LED D9/1');
add_line(mdl, '0..1 rev/1', 'Blue LED D11/1');
add_line(mdl, 'pot/1', 'Green LED D10/1');

% ================= CPU load of the 500 Hz step =================
add_block([lib '/CPU Load'], [mdl '/CPU Load'], 'Position', [60 460 220 530], ...
    'OutputPeak', 'on', 'PeakWindow', '1', ...     % peak of the last 1 s, updated every 1 s
    'OutputTime', 'on', 'Priority', '10000');      % priority: runs last in the step
add_block('simulink/Sinks/Display', [mdl '/Load %'], 'Position', [300 420 390 450]);
add_block('simulink/Sinks/Display', [mdl '/Peak % (1 s)'], 'Position', [300 485 390 515]);
add_block('simulink/Sinks/Display', [mdl '/Step time us'], 'Position', [300 530 390 560]);
add_line(mdl, 'CPU Load/1', 'Load %/1', 'autorouting', 'on');
add_line(mdl, 'CPU Load/2', 'Peak % (1 s)/1', 'autorouting', 'on');
add_line(mdl, 'CPU Load/3', 'Step time us/1', 'autorouting', 'on');
add_block('simulink/Sinks/Scope', [mdl '/CPU load'], 'Position', [440 457 470 487]);
add_line(mdl, 'CPU Load/1', 'CPU load/1', 'autorouting', 'on');

% Simulink honours block priorities only relative to other blocks with a
% priority: give the I/O blocks priority 1 so CPU Load (10000) runs last.
io = find_system(mdl, 'SearchDepth', 1, 'BlockType', 'MATLABSystem');
for k = 1:numel(io)
    if ~strcmp(get_param(io{k}, 'Name'), 'CPU Load')
        set_param(io{k}, 'Priority', '1');
    end
end

% ---- signal names and logging (logsout)
sig = {'Potentiometer A0', 1, 'pot_V'
       'Motor Driver',     1, 'V_applied'
       'Motor Encoder',    1, 'speed_rad_s'
       'Motor Encoder',    2, 'angle_rad'
       'rad to deg',       1, 'angle_deg'
       'CPU Load',         1, 'cpu_load'
       'CPU Load',         2, 'cpu_peak_1s'
       'CPU Load',         3, 'step_us'};
for k = 1:size(sig, 1)
    ph = get_param([mdl '/' sig{k, 1}], 'PortHandles');
    p = ph.Outport(sig{k, 2});
    set_param(p, 'Name', sig{k, 3}, 'DataLogging', 'on');
end

% ---- areas and notes
areas = {'Command: potentiometer (centre = stop)', [30 50 620 260]
         'Motor: DRV8838 driver and encoder (output shaft)', [630 50 1240 400]
         'LEDs: red = forward speed, blue = reverse, green = pot', [530 410 1240 680]
         'CPU load of the 500 Hz step (2 ms)', [30 410 520 580]};
for k = 1:size(areas, 1)
    add_block('built-in/Area', [mdl '/' areas{k, 1}], 'Position', areas{k, 2});
end
note = Simulink.Annotation(mdl, sprintf(['MotorControl R4 student test, 500 Hz (Ts = 2 ms).\n' ...
    'Run: Hardware > Monitor & Tune. Turn the potentiometer to drive the motor.\n' ...
    'Runs for 30 s (Stop time). The motor stops at the end, when you press Stop, when you double-click "Pot or Stop",\n' ...
    'or when Simulink / the PC disconnects (Motor Driver option).\n' ...
    'Motor Encoder: Pololu 29.86:1 gearmotor, 12 CPR encoder; output-shaft rad/s and rad.']));
note.Position = [30 -20 900 40];
note.HorizontalAlignment = 'left';

set_param(mdl, 'ZoomFactor', 'FitSystem');
save_system(mdl, f);
fprintf('Created %s\n', f);
end
