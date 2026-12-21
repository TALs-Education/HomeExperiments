classdef MCEncoderEstimator < MCBlockBase
    % MCEncoderEstimator Event-driven encoder speed and angle estimator (output shaft).
    %
    %   Alternative to the Motor Encoder block, from the R8 high-rate experiment:
    %   every encoder edge is time-stamped in hardware (48 MHz cycle counter), the
    %   uneven spacing of the 12 edges of a motor turn is calibrated online, and an
    %   observer predicts angle and speed every step (with a first-order motor model
    %   when the applied voltage is wired in) and corrects them at every edge with
    %   the edge's exact angle and time. Result on the reference station: no lag and
    %   the lowest noise of the estimators tried, which allows much higher controller
    %   gains than one-turn edge timing.
    %
    %   Uses the same pins as the Motor Encoder block: use one or the other in a model.
    %   Angles start at 0 at the first step. Runs on hardware only (outputs are zero
    %   in normal simulation).

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %Encoder pin A
        PinA = 2;
        %Encoder pin B
        PinB = 3;
        %Encoder pulses per motor revolution (per channel, 4x decoding)
        EncoderLines = 3;
        %Gear ratio (motor turns per output turn)
        GearRatio = 29.86;
        %Reverse direction
        ReverseDirection (1,1) logical = false;
        %Observer angle gain alpha (per edge, 0..1)
        Alpha = 0.5;
        %Observer speed gain beta (per edge)
        Beta = 0.15;
        %Use the applied voltage input (motor model prediction)
        UseVoltageInput (1,1) logical = true;
        %Motor gain (output rad/s per V)
        MotorGain = 7.45;
        %Motor time constant (s)
        MotorTimeConstant = 0.020;
        %Coulomb friction voltage (V)
        CoulombVoltage = 0.22;
        %Learn the edge calibration online
        LearnCalibration (1,1) logical = true;
        %Calibration learning rate (per steady turn)
        CalibrationRate = 0.05;
        %Initial edge offsets (12 values, counts)
        CalibrationTable = zeros(1, 12);
        %Stall timeout (s)
        StallTimeout = 0.1;
        %Output single-edge calibrated speed (rad/s)
        OutputSingleEdge (1,1) logical = false;
        %Output one-turn edge-timing speed (rad/s)
        OutputOneTurn (1,1) logical = false;
        %Output edge count (ticks)
        OutputTicks (1,1) logical = false;
        %Output last edge data (time since the first step [s], index) for analysis
        OutputEdgeData (1,1) logical = false;
    end

    properties (Access = private)
        Vprev = single(0);   % applied voltage of the previous step (model prediction)
    end

    properties (Constant, Hidden)
        DriverName = 'MC_EncEst';
        BlockTitle = 'Encoder Estimator';
    end

    methods
        function obj = MCEncoderEstimator(varargin)
            coder.allowpcode('plain');
            setProperties(obj, nargin, varargin{:});
        end

        function set.GearRatio(obj, val)
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'finite', 'positive'}, '', 'Gear ratio');
            obj.GearRatio = val;
        end

        function set.Alpha(obj, val)
            validateattributes(val, {'numeric'}, {'scalar', 'real', '>', 0, '<=', 1}, '', 'Alpha');
            obj.Alpha = val;
        end

        function set.Beta(obj, val)
            validateattributes(val, {'numeric'}, {'scalar', 'real', '>=', 0, '<=', 2}, '', 'Beta');
            obj.Beta = val;
        end

        function set.MotorTimeConstant(obj, val)
            validateattributes(val, {'numeric'}, {'scalar', 'real', 'positive'}, '', 'Motor time constant');
            obj.MotorTimeConstant = val;
        end

        function set.CalibrationTable(obj, val)
            validateattributes(val, {'numeric'}, {'numel', 12, 'real', 'finite'}, '', 'Initial edge offsets');
            obj.CalibrationTable = val;
        end

        function set.CalibrationRate(obj, val)
            validateattributes(val, {'numeric'}, {'scalar', 'real', '>=', 0, '<=', 1}, '', 'Calibration rate');
            obj.CalibrationRate = val;
        end
    end

    methods (Access = protected)
        function validatePropertiesImpl(obj)
            if obj.PinA == obj.PinB
                error('Encoder pin A and pin B must be different.');
            end
        end

        function setupImpl(obj, varargin)
            if coder.target('Rtw')
                coder.cinclude('MC_EncEst.h');
                tbl = single(obj.CalibrationTable(:)');
                rpc = single(2 * pi / (obj.EncoderLines * 4 * obj.GearRatio));
                coder.ceval('MC_EncEst_Setup', uint8(obj.PinA), uint8(obj.PinB), ...
                    uint8(obj.ReverseDirection), rpc, single(obj.Alpha), single(obj.Beta), ...
                    uint8(obj.UseVoltageInput), single(obj.MotorGain), single(obj.MotorTimeConstant), ...
                    single(obj.CoulombVoltage), uint8(obj.LearnCalibration), single(obj.CalibrationRate), ...
                    coder.rref(tbl), single(obj.StallTimeout));
            end
        end

        % Outputs depend only on the previous step's voltage (no direct feedthrough), so the
        % Motor Driver's applied-voltage output can be wired straight back to V.
        function varargout = outputImpl(obj, varargin)
            v = obj.Vprev;
            w = single(0); th = single(0); w1 = single(0); w12 = single(0);
            ticks = int32(0); et = single(0); eidx = int32(0); spread = single(0);
            if coder.target('Rtw')
                coder.ceval('MC_EncEst_Step', v, coder.wref(w), coder.wref(th), coder.wref(w1), ...
                    coder.wref(w12), coder.wref(ticks), coder.wref(et), coder.wref(eidx), coder.wref(spread));
            end
            varargout{1} = w;
            varargout{2} = th;
            k = 3;
            if obj.OutputSingleEdge
                varargout{k} = w1; k = k + 1;
            end
            if obj.OutputOneTurn
                varargout{k} = w12; k = k + 1;
            end
            if obj.OutputTicks
                varargout{k} = ticks; k = k + 1;
            end
            if obj.OutputEdgeData
                varargout{k} = et; k = k + 1;
                varargout{k} = eidx;
            end
        end

        function updateImpl(obj, varargin)
            if obj.UseVoltageInput
                obj.Vprev = single(varargin{1});
            end
        end

        function resetImpl(obj)
            obj.Vprev = single(0);
        end

        function flag = isInputDirectFeedthroughImpl(~, varargin)
            flag = false;
        end

        function releaseImpl(~)
            if coder.target('Rtw')
                coder.ceval('MC_EncEst_Release');
            end
        end

        function n = getNumInputsImpl(obj)
            n = double(obj.UseVoltageInput);
        end

        function n = getNumOutputsImpl(obj)
            n = 2 + double(obj.OutputSingleEdge) + double(obj.OutputOneTurn) + ...
                double(obj.OutputTicks) + 2 * double(obj.OutputEdgeData);
        end

        function varargout = getOutputNamesImpl(obj)
            names = obj.outputLabels();
            varargout = names(1:nargout);
        end

        function varargout = getInputNamesImpl(~)
            varargout = {'V'};
        end

        function varargout = getOutputSizeImpl(obj)
            varargout = repmat({[1 1]}, 1, obj.getNumOutputsImpl());
        end

        function varargout = getOutputDataTypeImpl(obj)
            t = repmat({'single'}, 1, 2);
            if obj.OutputSingleEdge, t{end+1} = 'single'; end
            if obj.OutputOneTurn, t{end+1} = 'single'; end
            if obj.OutputTicks, t{end+1} = 'int32'; end
            if obj.OutputEdgeData, t{end+1} = 'single'; t{end+1} = 'int32'; end
            varargout = t;
        end

        function varargout = isOutputComplexImpl(obj)
            varargout = repmat({false}, 1, obj.getNumOutputsImpl());
        end

        function varargout = isOutputFixedSizeImpl(obj)
            varargout = repmat({true}, 1, obj.getNumOutputsImpl());
        end

        function flag = isInactivePropertyImpl(obj, prop)
            flag = (any(strcmp(prop, {'MotorGain', 'MotorTimeConstant', 'CoulombVoltage'})) && ~obj.UseVoltageInput) || ...
                (strcmp(prop, 'CalibrationRate') && ~obj.LearnCalibration);
        end

        function s = iconDetail(obj)
            s = sprintf('A:%d B:%d  1:%g  observer', obj.PinA, obj.PinB, obj.GearRatio);
        end

        function names = inputLabels(obj)
            if obj.UseVoltageInput
                names = {'V'};
            else
                names = {};
            end
        end

        function names = outputLabels(obj)
            names = {'rad/s', 'rad'};
            if obj.OutputSingleEdge, names{end+1} = 'rad/s 1-edge'; end
            if obj.OutputOneTurn, names{end+1} = 'rad/s 1-turn'; end
            if obj.OutputTicks, names{end+1} = 'ticks'; end
            if obj.OutputEdgeData, names{end+1} = 'edge t'; names{end+1} = 'edge idx'; end
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'Encoder Estimator (MotorControl, Uno R4)', ...
                'Text', ['Event-driven speed and angle observer for the gearmotor encoder. ' ...
                'Edges are time-stamped in hardware, the edge spacing is calibrated online, and the ' ...
                'estimate is predicted every step and corrected at every edge. Wire the applied ' ...
                'voltage (Motor Driver output) to V for the model prediction.' newline newline ...
                'Uses the encoder pins: do not use it together with the Motor Encoder block.' newline ...
                'Outputs: output-shaft rad/s and rad (single), optional comparison speeds, ticks and edge data.'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            enc = matlab.system.display.Section('Title', 'Encoder and gear', ...
                'PropertyList', {'PinA', 'PinB', 'EncoderLines', 'GearRatio', 'ReverseDirection'});
            obs = matlab.system.display.Section('Title', 'Observer', ...
                'PropertyList', {'Alpha', 'Beta', 'UseVoltageInput', 'MotorGain', 'MotorTimeConstant', ...
                'CoulombVoltage', 'StallTimeout'});
            cal = matlab.system.display.Section('Title', 'Edge calibration', ...
                'PropertyList', {'LearnCalibration', 'CalibrationRate', 'CalibrationTable'});
            out = matlab.system.display.Section('Title', 'Outputs', ...
                'PropertyList', {'OutputSingleEdge', 'OutputOneTurn', 'OutputTicks', 'OutputEdgeData', 'SampleTime'});
            groups = [enc, obs, cal, out];
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'Encoder Estimator (MotorControl)';
        end

        function updateBuildInfo(buildInfo, context)
            % Internal (TA) block: its driver lives beside this file, not in MotorControlBlocks.
            if context.isCodeGenTarget('rtw')
                rootDir = fileparts(mfilename('fullpath'));
                addIncludePaths(buildInfo, fullfile(rootDir, 'include'));
                addIncludeFiles(buildInfo, 'MC_EncEst.h');
                if isequal(get_param(buildInfo.ModelName, 'SystemTargetFile'), 'ert.tlc')
                    addSourcePaths(buildInfo, fullfile(rootDir, 'src'));
                    addSourceFiles(buildInfo, 'MC_EncEst.cpp', fullfile(rootDir, 'src'), 'BlockModules');
                end
            end
        end
    end
end
