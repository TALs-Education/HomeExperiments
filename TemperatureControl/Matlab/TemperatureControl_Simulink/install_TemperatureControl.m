function install_TemperatureControl(option)
% INSTALL_TEMPERATURECONTROL Sets up MATLAB for the Temperature Control lab.
%
%   install_TemperatureControl              adds the Matlab folder and its
%                                           TemperatureControlBlocks subfolder
%                                           to the MATLAB path, saves the path,
%                                           builds the block library and checks
%                                           the setup.
%   install_TemperatureControl('uninstall') removes both folders from the path.
%
%   The custom blocks (Analog Input, PWM) are MATLAB System objects with C++
%   drivers. A Simulink model stores only the class name and parameters, so
%   the folder must be on the MATLAB path on every machine.
%   Adapted from install_HexaMotor_V03 (TALs-Education/HexaMotor).

if nargin < 1
    option = '';
end
root = fileparts(mfilename('fullpath'));
blocksDir = fullfile(root, 'TemperatureControlBlocks');
dirs = {root, blocksDir};
tag = '% TemperatureControl';

if strcmpi(option, 'uninstall')
    for k = 1:numel(dirs)
        if contains([pathsep path pathsep], [pathsep dirs{k} pathsep], 'IgnoreCase', true)
            rmpath(dirs{k});
        end
    end
    saveThePath(dirs, false, tag);
    fprintf('Removed %s and %s from the MATLAB path.\n', root, blocksDir);
    return;
elseif ~isempty(option)
    error('Unknown option ''%s''. Use install_TemperatureControl or install_TemperatureControl(''uninstall'').', option);
end

fprintf('Temperature Control setup\n');
fprintf('  MATLAB %s (R%s)\n', version, version('-release'));
fprintf('  Folder %s\n\n', root);
problems = 0;

%% Required products
if ~license('test', 'Simulink') || isempty(ver('simulink'))
    fprintf('MISSING: Simulink.\n');
    problems = problems + 1;
end
spkgs = {};
try
    installed = matlabshared.supportpkg.getInstalled;
    spkgs = {installed.Name};
catch
end
needed = {'Simulink Support Package for Arduino Hardware'};
for k = 1:numel(needed)
    if ~any(strcmp(spkgs, needed{k}))
        fprintf('MISSING: %s (Home > Add-Ons > Get Hardware Support Packages).\n', needed{k});
        problems = problems + 1;
    end
end

%% Path
if ~isfolder(blocksDir)
    error('TemperatureControlBlocks folder not found next to install_TemperatureControl (%s).', blocksDir);
end
addpath(root, blocksDir);
saveThePath(dirs, true, tag);

%% Blocks
classes = {'TCBlockBase', 'TCAnalogInput', 'TCPWM', 'TCTachometer'};
for c = classes
    if ~exist(c{1}, 'class')
        fprintf('PROBLEM: block class %s not found.\n', c{1});
        problems = problems + 1;
    else
        d = fileparts(which(c{1}));
        if ~strcmpi(d, blocksDir)
            fprintf('PROBLEM: %s is found in %s instead of TemperatureControlBlocks.\n', c{1}, d);
            problems = problems + 1;
        end
    end
end
try
    createTCBlocksLibrary();
catch err
    fprintf('PROBLEM: could not create the TemperatureControlBlocks library: %s\n', err.message);
    problems = problems + 1;
end
try
    lb = LibraryBrowser.LibraryBrowser2;
    refresh(lb);
catch
    % Library Browser not open; it reads slblocks.m when it opens
end

fprintf('\n');
if problems == 0
    fprintf(['Setup complete. Blocks: Library Browser > Temperature Control (Uno R4 Minima).\n' ...
        'Board settings for a model: Hardware board = Arduino Uno R4 Minima.\n']);
else
    fprintf('Setup finished with %d problem(s); see the messages above.\n', problems);
end
end


function saveThePath(dirs, adding, tag)
% Saves the path. Without write access to pathdef.m, puts an addpath line in
% startup.m in the user folder.
if savepath == 0
    if adding
        fprintf('Added %s to the MATLAB path (saved).\n', strjoin(dirs, ' and '));
    end
    return;
end
up = userpath;
if isempty(up)
    fprintf(['WARNING: Could not save the path. Run install_TemperatureControl again in each ' ...
        'session, or start MATLAB as administrator and run it once.\n']);
    return;
end
startupFile = fullfile(up, 'startup.m');
entry = sprintf('addpath(''%s''); %s', strjoin(dirs, ''', '''), tag);
txt = '';
if isfile(startupFile)
    txt = fileread(startupFile);
end
lines = strsplit(txt, {'\r\n', '\n'}, 'CollapseDelimiters', false);
lines = lines(~contains(lines, tag));
if adding
    lines{end+1} = entry;
end
lines = lines(~cellfun(@isempty, lines));
fid = fopen(startupFile, 'w');
if fid < 0
    fprintf('WARNING: Could not save the path or write %s.\n', startupFile);
    return;
end
fprintf(fid, '%s\n', lines{:});
fclose(fid);
if adding
    fprintf('Added %s to the MATLAB path (in %s, since pathdef.m is read-only).\n', ...
        strjoin(dirs, ' and '), startupFile);
end
end
