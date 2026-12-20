function createTCBlocksLibrary()
% CREATETCBLOCKSLIBRARY Builds TemperatureControlBlocks.slx with the custom
%   Uno R4 blocks for the Temperature Control board: Analog Input (external
%   AREF, averaging, degC output) and PWM (500 Hz - 50 kHz, high resolution).
%   Safe to re-run; it rebuilds the library.

libName = 'TemperatureControlBlocks';
libDir  = fileparts(mfilename('fullpath'));
libFile = fullfile(libDir, [libName '.slx']);

if bdIsLoaded(libName)
    close_system(libName, 0);
end
if isfile(libFile)
    delete(libFile);
end

blocks = {
    'Analog Input', 'TCAnalogInput', [100  80 280 160]
    'PWM',          'TCPWM',         [340  80 520 160]
    'Tachometer',   'TCTachometer',  [580  80 760 160]
    };

new_system(libName, 'Library');
for k = 1:size(blocks, 1)
    add_block('simulink/User-Defined Functions/MATLAB System', ...
        [libName '/' blocks{k, 1}], 'System', blocks{k, 2}, 'Position', blocks{k, 3});
end
set_param(libName, 'EnableLBRepository', 'on');
save_system(libName, libFile);
close_system(libName, 0);

fprintf('Created %s\n', libFile);
end
