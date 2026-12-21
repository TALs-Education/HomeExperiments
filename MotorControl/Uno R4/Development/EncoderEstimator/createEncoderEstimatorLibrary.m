function createEncoderEstimatorLibrary()
% CREATEENCODERESTIMATORLIBRARY Builds MotorControlResearchBlocks.slx with the Encoder Estimator block
%   (event-driven speed/angle observer with online edge calibration). Not part of the student package.
%   It needs the MotorControlBlocks folder of the package on the path (base class MCBlockBase);
%   this function adds ../../Simulink/MotorControlBlocks.

libName = 'MotorControlResearchBlocks';
libDir  = fileparts(mfilename('fullpath'));
libFile = fullfile(libDir, [libName '.slx']);
addpath(libDir, fullfile(libDir, '..', '..', 'Simulink', 'MotorControlBlocks'));

if bdIsLoaded(libName)
    close_system(libName, 0);
end
if isfile(libFile)
    delete(libFile);
end
new_system(libName, 'Library');
add_block('simulink/User-Defined Functions/MATLAB System', [libName '/Encoder Estimator'], ...
    'System', 'MCEncoderEstimator', 'Position', [60 40 250 160]);
set_param(libName, 'EnableLBRepository', 'on');
save_system(libName, libFile);
close_system(libName, 0);
fprintf('Created %s\n', libFile);
end
