classdef MCMotorDriver < MCBlockBase
    % MCMotorDriver DC motor voltage command for the DRV8838 (MotorControl shield).
    %
    %   Input: motor voltage [V]. Output to the DRV8838:
    %     EN (PWM pin)  duty  = |V| / supply voltage   (clamped to 0..1)
    %     PH (phase pin)      = LOW for V >= 0, HIGH for V < 0
    %                           (inverted with "Reverse direction")
    %   With the MotorControl shield, a positive voltage gives a positive
    %   Motor Encoder speed.
    %
    %   PWM: high-resolution GPT timer PWM (from the HexaMotor V03 PWM block),
    %   20 kHz by default (inaudible, 2400 duty steps). The DRV8838 accepts
    %   up to 250 kHz.
    %
    %   The motor is stopped (duty 0, PHASE low) when the model stops, and
    %   (option, on by default) when the PC disconnects: USB serial DTR low.
    %   The disconnect stop latches until the model restarts.
    %   On the MotorControl_PCB_V01 shield the motor supply is the board 5 V,
    %   so the default supply voltage is 5 V. Commands above it saturate.
    %
    %   Runs on hardware only (generated code).

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %PWM pin (DRV8838 EN)
        PwmPin = 5;
        %Phase pin (DRV8838 PH)
        PhasePin = 4;
        %Supply voltage (V)
        SupplyVoltage = 5;
        %PWM frequency (Hz)
        Frequency = 20000;
        %Reverse direction
        ReverseDirection (1,1) logical = false;
        %Stop the motor when the PC disconnects (external mode)
        StopOnDisconnect (1,1) logical = true;
        %Output applied voltage (V)
        OutputVoltage (1,1) logical = false;
    end

    properties (Constant, Hidden)
        DriverName = 'MC_MotorDriver';
        BlockTitle = 'Motor Driver';
    end

    properties (Access = private)
        Index = uint8(255);
    end

    methods
        function obj = MCMotorDriver(varargin)
            coder.allowpcode('plain');
            setProperties(obj, nargin, varargin{:});
        end

        function set.PwmPin(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', 'nonnegative', '<=', 255}, '', 'PWM pin');
            obj.PwmPin = val;
        end

        function set.PhasePin(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', 'nonnegative', '<=', 255}, '', 'Phase pin');
            obj.PhasePin = val;
        end

        function set.SupplyVoltage(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', 'positive', '<=', 11}, '', 'Supply voltage');
            obj.SupplyVoltage = val;
        end

        function set.Frequency(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', '>=', 100, '<=', 250000}, '', 'PWM frequency');
            obj.Frequency = val;
        end
    end

    methods (Access = protected)
        function validatePropertiesImpl(obj)
            if obj.PwmPin == obj.PhasePin
                error('PWM pin and phase pin must be different.');
            end
        end

        function setupImpl(obj)
            if coder.target('Rtw')
                coder.cinclude('MC_MotorDriver.h');
                idx = uint8(255);
                status = int32(0);
                status = coder.ceval('MC_Motor_Setup', uint8(obj.PwmPin), ...
                    uint8(obj.PhasePin), single(obj.Frequency), ...
                    uint8(obj.StopOnDisconnect), coder.wref(idx));
                if status == 0
                    obj.Index = idx;
                end
            end
        end

        function varargout = stepImpl(obj, voltage)
            v = single(voltage);
            vmax = single(obj.SupplyVoltage);
            if ~(v == v)            % NaN -> stop
                v = single(0);
            end
            v = min(max(v, -vmax), vmax);
            duty = abs(v) / vmax;
            negative = v < 0;
            phaseHigh = uint8(xor(negative, obj.ReverseDirection));
            applied = uint8(1);
            if coder.target('Rtw')
                applied = coder.ceval('MC_Motor_Set', obj.Index, duty, phaseHigh);
            end
            if obj.OutputVoltage
                if applied == 0
                    v = single(0);   % held stopped (PC disconnected)
                end
                varargout{1} = v;
            end
        end

        function releaseImpl(~)
            if coder.target('Rtw')
                coder.ceval('MC_Motor_Release');
            end
        end

        function n = getNumInputsImpl(~)
            n = 1;
        end

        function n = getNumOutputsImpl(obj)
            n = double(obj.OutputVoltage);
        end

        function name = getInputNamesImpl(~)
            name = 'V';
        end

        function name = getOutputNamesImpl(~)
            name = 'V applied';
        end

        function s = getOutputSizeImpl(~)
            s = [1 1];
        end

        function t = getOutputDataTypeImpl(~)
            t = 'single';
        end

        function c = isOutputComplexImpl(~)
            c = false;
        end

        function f = isOutputFixedSizeImpl(~)
            f = true;
        end

        function s = iconDetail(obj)
            s = sprintf('EN:D%d PH:D%d  %g V  %g kHz', obj.PwmPin, obj.PhasePin, ...
                obj.SupplyVoltage, obj.Frequency / 1000);
        end

        function names = inputLabels(~)
            names = {'V'};
        end

        function names = outputLabels(obj)
            if obj.OutputVoltage
                names = {'V applied'};
            else
                names = {};
            end
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'Motor Driver DRV8838 (MotorControl, Uno R4)', ...
                'Text', ['Drives the DC motor with a voltage command [V]: PWM duty = ' ...
                '|V| / supply voltage on the EN pin, direction on the PH pin. Commands ' ...
                'beyond the supply voltage saturate. The motor stops when the model stops ' ...
                '(stop time or Stop) and, with "Stop the motor when the PC disconnects", ' ...
                'as soon as Simulink disconnects or the USB port closes (until the model ' ...
                'restarts). Turn that option off for a model deployed to run without ' ...
                'the PC.' newline newline ...
                'MotorControl_PCB_V01: EN = D5, PH = D4 (D6 with the DRV8837 jumper), ' ...
                'supply = board 5 V.' newline newline ...
                'Don''t use the PWM pin in another PWM block. D4/D5 share timer GPT2: ' ...
                'D4 as the phase output is fine.'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            groups = matlab.system.display.Section('Title', 'Parameters', ...
                'PropertyList', {'PwmPin', 'PhasePin', 'SupplyVoltage', 'Frequency', ...
                'ReverseDirection', 'StopOnDisconnect', 'OutputVoltage', 'SampleTime'});
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'Motor Driver DRV8838 (MotorControl)';
        end

        function updateBuildInfo(buildInfo, context)
            MCBlockBase.addDriver(buildInfo, context, 'MC_PWM');
            MCBlockBase.addDriver(buildInfo, context, 'MC_MotorDriver');
        end
    end
end
