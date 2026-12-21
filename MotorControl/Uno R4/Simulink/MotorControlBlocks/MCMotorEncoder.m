classdef MCMotorEncoder < MCBlockBase
    % MCMotorEncoder Gearmotor encoder: output-shaft speed [rad/s] and angle [rad].
    %
    %   Quadrature encoder on the MOTOR shaft (Pololu micro metal gearmotor
    %   magnetic encoder: 3 pulses per channel per motor turn = 12 counts in
    %   4x). The gear ratio converts to the gearbox OUTPUT shaft:
    %
    %     speed [rad/s] = motor speed / gear ratio
    %     angle [rad]   = 2*pi * counts / (lines * edges-per-line * gear ratio)
    %
    %   Speed comes from the time between edges (moving average of the last
    %   N intervals, adapted from the HexaMotor V03 Encoder Velocity block):
    %   better resolution than counting pulses per sample at low and medium
    %   speed. Speed is 0 after the stall timeout. The angle comes from the
    %   edge count (no drift).
    %
    %   Direction: with the MotorControl shield, a positive Motor Driver
    %   voltage gives a positive speed and an increasing angle. Use
    %   "Reverse direction" if the motor or encoder is wired the other way.
    %
    %   Runs on hardware only (generated code). In normal simulation the
    %   outputs are zero.

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %Encoder pin A
        PinA = 2;
        %Encoder pin B
        PinB = 3;
        %Encoder pulses per motor revolution (per channel)
        EncoderLines = 3;
        %Edges used
        EdgeMode = 'A and B both edges (4x)';
        %Gear ratio (motor turns per output turn)
        GearRatio = 29.86;
        %Reverse direction
        ReverseDirection (1,1) logical = false;
        %Moving average window (edge intervals)
        WindowLength = 12;
        %Maximum window time (s), 0 = fixed window of N intervals
        MaxWindowTime = 0.01;
        %Stall timeout (s)
        StallTimeout = 0.1;
        %Decay speed while waiting for the next edge
        DecayWhenSlowing (1,1) logical = true;
        %Decay tolerance (x average interval)
        DecayTolerance = 1.5;
        %Count anchor time constant (s), 0 = off
        CountAnchorTime = 0.1;
        %Output filter time constant (s), 0 = off
        OutputFilterTime = 0;
        %Edge time stamps
        TimeStamps = 'micros()';
        %Raise edge interrupt priority above USB
        RaiseEdgePriority (1,1) logical = false;
        %Output motor-shaft speed (rad/s)
        OutputMotorSpeed (1,1) logical = false;
        %Output edge count (ticks)
        OutputTicks (1,1) logical = false;
        %Output last edge time (s since start) and its count, for analysis
        OutputEdgeTime (1,1) logical = false;
    end

    properties (Constant, Hidden)
        DriverName = 'MC_MotorEncoder';
        BlockTitle = 'Motor Encoder';
        TimeStampsSet = matlab.system.StringSet({'micros()', 'cycle counter (48 MHz)'});
        EdgeModeSet = matlab.system.StringSet({ ...
            'A rising (1x)', 'A both edges (2x)', 'A and B both edges (4x)'});
    end

    properties (Access = private)
        Index = uint8(255);
    end

    methods
        function obj = MCMotorEncoder(varargin)
            coder.allowpcode('plain');
            setProperties(obj, nargin, varargin{:});
        end

        function set.PinA(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', 'nonnegative', '<=', 255}, '', 'Encoder pin A');
            obj.PinA = val;
        end

        function set.PinB(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', 'nonnegative', '<=', 255}, '', 'Encoder pin B');
            obj.PinB = val;
        end

        function set.EncoderLines(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', 'positive'}, '', 'Encoder pulses per revolution');
            obj.EncoderLines = val;
        end

        function set.GearRatio(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', 'positive'}, '', 'Gear ratio');
            obj.GearRatio = val;
        end

        function set.WindowLength(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', '>=', 1, '<=', 48}, '', 'Moving average window');
            obj.WindowLength = val;
        end

        function set.MaxWindowTime(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', '>=', 0, '<=', 10}, '', 'Maximum window time');
            obj.MaxWindowTime = val;
        end

        function set.StallTimeout(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', '>=', 1e-4, '<=', 10}, '', 'Stall timeout');
            obj.StallTimeout = val;
        end

        function set.DecayTolerance(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', '>=', 1, '<=', 10}, '', 'Decay tolerance');
            obj.DecayTolerance = val;
        end

        function set.CountAnchorTime(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', '>=', 0, '<=', 100}, '', 'Count anchor time constant');
            obj.CountAnchorTime = val;
        end

        function set.OutputFilterTime(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', '>=', 0, '<=', 10}, '', 'Output filter time constant');
            obj.OutputFilterTime = val;
        end
    end

    methods (Access = protected)
        function validatePropertiesImpl(obj)
            if obj.PinA == obj.PinB
                error('Encoder pin A and pin B must be different.');
            end
        end

        function setupImpl(obj)
            if coder.target('Rtw')
                coder.cinclude('MC_MotorEncoder.h');
                idx = uint8(255);
                status = int32(0);
                status = coder.ceval('MC_Enc_Setup', uint8(obj.PinA), uint8(obj.PinB), ...
                    uint8(obj.edgeMultiplier()), uint8(obj.WindowLength), ...
                    uint32(round(obj.StallTimeout * 1e6)), uint8(obj.DecayWhenSlowing), ...
                    single(obj.DecayTolerance), uint32(round(obj.MaxWindowTime * 1e6)), ...
                    single(obj.CountAnchorTime), single(obj.OutputFilterTime), ...
                    uint8(obj.ReverseDirection), uint8(strcmp(obj.TimeStamps, 'cycle counter (48 MHz)')), ...
                    uint8(obj.RaiseEdgePriority), coder.wref(idx));
                if status == 0
                    obj.Index = idx;
                end
            end
        end

        function varargout = stepImpl(obj)
            edgeRate = single(0);
            count = int32(0);
            if coder.target('Rtw')
                edgeRate = coder.ceval('MC_Enc_Read', obj.Index, coder.wref(count));
            end
            radPerEdge = single(2 * pi / obj.edgesPerMotorRev());
            motorSpeed = edgeRate * radPerEdge;
            varargout{1} = motorSpeed / single(obj.GearRatio);                % output shaft rad/s
            varargout{2} = single(count) * (radPerEdge / single(obj.GearRatio)); % output shaft rad
            k = 3;
            if obj.OutputMotorSpeed
                varargout{k} = motorSpeed;
                k = k + 1;
            end
            if obj.OutputTicks
                varargout{k} = count;
                k = k + 1;
            end
            if obj.OutputEdgeTime
                et = single(0);
                ec = int32(0);
                if coder.target('Rtw')
                    et = coder.ceval('MC_Enc_LastEdge', obj.Index, coder.wref(ec));
                end
                varargout{k} = et;
                varargout{k + 1} = ec;
            end
        end

        function releaseImpl(~)
            if coder.target('Rtw')
                coder.ceval('MC_Enc_Release');
            end
        end

        function n = getNumInputsImpl(~)
            n = 0;
        end

        function n = getNumOutputsImpl(obj)
            n = 2 + double(obj.OutputMotorSpeed) + double(obj.OutputTicks) + 2 * double(obj.OutputEdgeTime);
        end

        function varargout = getOutputNamesImpl(obj)
            names = obj.outputLabels();
            varargout = names(1:nargout);
        end

        function varargout = getOutputSizeImpl(obj)
            varargout = repmat({[1 1]}, 1, obj.getNumOutputsImpl());
        end

        function varargout = getOutputDataTypeImpl(obj)
            t = repmat({'single'}, 1, obj.getNumOutputsImpl());
            if obj.OutputTicks
                t{3 + double(obj.OutputMotorSpeed)} = 'int32';
            end
            if obj.OutputEdgeTime
                t{end} = 'int32';
            end
            varargout = t;
        end

        function varargout = isOutputComplexImpl(obj)
            varargout = repmat({false}, 1, obj.getNumOutputsImpl());
        end

        function varargout = isOutputFixedSizeImpl(obj)
            varargout = repmat({true}, 1, obj.getNumOutputsImpl());
        end

        function flag = isInactivePropertyImpl(obj, prop)
            flag = strcmp(prop, 'DecayTolerance') && ~obj.DecayWhenSlowing;
        end

        function s = iconDetail(obj)
            s = sprintf('A:%d B:%d  %g CPR  1:%g', obj.PinA, obj.PinB, ...
                obj.edgesPerMotorRev(), obj.GearRatio);
        end

        function names = outputLabels(obj)
            names = {'rad/s', 'rad'};
            if obj.OutputMotorSpeed
                names{end+1} = 'motor rad/s';
            end
            if obj.OutputTicks
                names{end+1} = 'ticks';
            end
            if obj.OutputEdgeTime
                names{end+1} = 'edge t';
                names{end+1} = 'edge count';
            end
        end
    end

    methods (Access = private)
        function m = edgeMultiplier(obj)
            switch obj.EdgeMode
                case 'A rising (1x)'
                    m = 1;
                case 'A both edges (2x)'
                    m = 2;
                otherwise
                    m = 4;
            end
        end

        function n = edgesPerMotorRev(obj)
            n = obj.EncoderLines * obj.edgeMultiplier();
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'Motor Encoder (MotorControl, Uno R4)', ...
                'Text', ['Encoder on the motor shaft of a gearmotor. Outputs the OUTPUT-shaft ' ...
                'speed (rad/s, from the time between encoder edges) and angle (rad, from ' ...
                'the edge count) using the gear ratio.' newline newline ...
                'Default: Pololu micro metal gearmotor 29.86:1 (nominal 30:1) with the ' ...
                '12 CPR magnetic encoder (3 pulses per channel, 4x), pins D2/D3.' newline newline ...
                'Outputs: rad/s (single), rad (single); optional motor-shaft rad/s and ' ...
                'ticks (int32, edge count). Use the rad to deg block for degrees.'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            enc = matlab.system.display.Section('Title', 'Encoder and gear', ...
                'PropertyList', {'PinA', 'PinB', 'EncoderLines', 'EdgeMode', ...
                'GearRatio', 'ReverseDirection'});
            meas = matlab.system.display.Section('Title', 'Speed measurement', ...
                'PropertyList', {'WindowLength', 'MaxWindowTime', 'StallTimeout', ...
                'DecayWhenSlowing', 'DecayTolerance', 'CountAnchorTime', 'OutputFilterTime'});
            % TimeStamps, RaiseEdgePriority and OutputEdgeTime (advanced options) are
            % left out of the dialog on purpose; they can be set with set_param.
            out = matlab.system.display.Section('Title', 'Outputs', ...
                'PropertyList', {'OutputMotorSpeed', 'OutputTicks', 'SampleTime'});
            groups = [enc, meas, out];
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'Motor Encoder (MotorControl)';
        end

        function updateBuildInfo(buildInfo, context)
            MCBlockBase.addDriver(buildInfo, context, 'MC_MotorEncoder');
        end
    end
end
