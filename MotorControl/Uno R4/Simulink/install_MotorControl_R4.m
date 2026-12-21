function install_MotorControl_R4(option)
% INSTALL_MOTORCONTROL_R4 Sets up MATLAB for the MotorControl (Uno R4 Minima) models.
%
%   install_MotorControl_R4              adds this folder and MotorControlBlocks
%                                        to the MATLAB path, saves it, builds the
%                                        block library if missing and checks
%                                        the setup.
%   install_MotorControl_R4('uninstall') removes both folders from the path.
%
%   The blocks (Motor Driver, Motor Encoder, PWM, Analog Input) are MATLAB
%   System objects with C++ drivers in MotorControlBlocks. A model stores only
%   the class name and parameters, so the folder must be on the path. The
%   models also add it when they open (PreLoadFcn).

if nargin < 1
    option = '';
end
root = fileparts(mfilename('fullpath'));
blocksDir = fullfile(root, 'MotorControlBlocks');
dirs = {root, blocksDir};

if strcmpi(option, 'uninstall')
    rmpath(dirs{:});
    savepath;
    fprintf('Removed %s and %s from the MATLAB path.\n', root, blocksDir);
    return;
elseif ~isempty(option)
    error('Unknown option ''%s''.', option);
end

fprintf('MotorControl R4 setup (MATLAB R%s)\n', version('-release'));
problems = 0;
try
    installed = matlabshared.supportpkg.getInstalled;
    if ~any(strcmp({installed.Name}, 'Simulink Support Package for Arduino Hardware'))
        fprintf('MISSING: Simulink Support Package for Arduino Hardware.\n');
        problems = problems + 1;
    end
catch
end

addpath(root, blocksDir);
if savepath ~= 0
    fprintf(['Could not save the path (no write access to pathdef.m). ' ...
        'Run install_MotorControl_R4 in each session, or add it to startup.m.\n']);
end

classes = {'MCBlockBase', 'MCMotorDriver', 'MCMotorEncoder', 'MCPWM', 'MCAnalogInput'};
for c = classes
    if ~exist(c{1}, 'class')
        fprintf('PROBLEM: block class %s not found.\n', c{1});
        problems = problems + 1;
    end
end
if ~isfile(fullfile(blocksDir, 'MotorControlBlocks.slx'))
    createMotorControlLibrary();
end

if problems == 0
    fprintf('Setup complete. Library Browser: "MotorControl (Uno R4 Minima)".\n');
    fprintf('Test: open MotorControl_StudentTest_R4.slx and press Hardware > Monitor & Tune.\n');
else
    fprintf('Setup finished with %d problem(s).\n', problems);
end
end
