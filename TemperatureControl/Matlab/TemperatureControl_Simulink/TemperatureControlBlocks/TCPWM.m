classdef TCPWM < TCBlockBase
    % TCPWM High-resolution PWM at 1-5 kHz for the Temperature Control board.
    %
    %   Drives a GPT timer output of the Arduino Uno R4 Minima with the duty
    %   in raw timer counts. The resolution is the full timer period,
    %   48 MHz / frequency: 48000 counts (15.6 bits) at 1 kHz, 9600 counts
    %   (13.2 bits) at 5 kHz. The stock PWM block uses 8 bits.
    %
    %   The frequency is limited to 1-5 kHz because the heater MOSFETs
    %   (AO3400A) are switched straight from the MCU pin, with no gate
    %   driver: each slow edge dissipates energy in the MOSFET, so fewer
    %   edges per second keep it cool, and the long period gives the fine
    %   duty resolution.
    %
    %   Temperature Control board: Heater 1 = D9 (GPT7), Heater 2 = D10
    %   (GPT3), fan = D11 (GPT1). Only one pin per GPT channel can be used.
    %
    %   Input:  duty (0 to 1, or 0 to 100 %, clamped)
    %   Output (optional): counts - timer counts per period
    %
    %   Adapted from R4PWM of the HexaMotor V03 blocks
    %   (TALs-Education/HexaMotor).
    %
    %   Runs on hardware only (generated code). When the model stops, every
    %   output is set to 0 %.

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %Pin
        Pin = 9;
        %Duty cycle input range
        DutyRange = '0 to 100 (%)';
        %Frequency (Hz), 1000 to 5000
        Frequency = 1000;
        %Output timer counts per period
        OutputCounts (1,1) logical = false;
    end

    properties (Constant, Hidden)
        DriverName = 'MW_TCPWM';
        BlockTitle = 'PWM';
        DutyRangeSet = matlab.system.StringSet({'0 to 100 (%)', '0 to 1'});
        % Uno R4 Minima pins with a GPT output (AGT pins excluded)
        GptPins = [0 1 2 3 4 5 6 7 8 9 10 11 12 13 18 19];
    end

    properties (Access = private)
        Index = uint8(255);
    end

    methods
        function obj = TCPWM(varargin)
            coder.allowpcode('plain');
            setProperties(obj, nargin, varargin{:});
        end

        function set.Pin(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', 'nonnegative', '<=', 255}, '', 'Pin');
            obj.Pin = val;
        end

        function set.Frequency(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', '>=', 1000, '<=', 5000}, '', 'Frequency');
            obj.Frequency = val;
        end
    end

    methods (Access = protected)
        function validatePropertiesImpl(obj)
            if ~any(obj.Pin == obj.GptPins)
                error(['Pin %d has no GPT timer output. Use D0-D13, A4 or A5 ' ...
                    '(pin 18 or 19); Temperature Control: D9, D10, D11.'], obj.Pin);
            end
        end

        function setupImpl(obj)
            if coder.target('Rtw')
                coder.cinclude('MW_TCPWM.h');
                idx = uint8(255);
                status = int32(0);
                status = coder.ceval('MW_TCPWM_Setup', uint8(obj.Pin), ...
                    single(obj.Frequency), coder.wref(idx));
                if status == 0
                    obj.Index = idx;
                end
            end
        end

        function varargout = stepImpl(obj, duty)
            d = single(duty);
            if strcmp(obj.DutyRange, '0 to 100 (%)')
                d = d / single(100);
            end
            counts = uint32(0);
            if coder.target('Rtw')
                coder.ceval('MW_TCPWM_SetDuty', obj.Index, d);
                if obj.OutputCounts
                    counts = coder.ceval('MW_TCPWM_PeriodCounts', obj.Index);
                end
            end
            if obj.OutputCounts
                varargout{1} = counts;
            end
        end

        function releaseImpl(~)
            if coder.target('Rtw')
                coder.ceval('MW_TCPWM_Release');
            end
        end

        function n = getNumInputsImpl(~)
            n = 1;
        end

        function n = getNumOutputsImpl(obj)
            n = double(obj.OutputCounts);
        end

        function name = getInputNamesImpl(~)
            name = 'duty';
        end

        function name = getOutputNamesImpl(~)
            name = 'counts';
        end

        function s = getOutputSizeImpl(~)
            s = [1 1];
        end

        function t = getOutputDataTypeImpl(~)
            t = 'uint32';
        end

        function c = isOutputComplexImpl(~)
            c = false;
        end

        function f = isOutputFixedSizeImpl(~)
            f = true;
        end

        function s = iconDetail(obj)
            s = sprintf('D%d  %g kHz  %d counts', obj.Pin, obj.Frequency / 1000, ...
                round(48e6 / obj.Frequency));
        end

        function names = inputLabels(obj)
            if strcmp(obj.DutyRange, '0 to 100 (%)')
                names = {'duty %'};
            else
                names = {'duty'};
            end
        end

        function names = outputLabels(obj)
            if obj.OutputCounts
                names = {'counts'};
            else
                names = {};
            end
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'PWM (Temperature Control, Uno R4, 1-5 kHz)', ...
                'Text', ['High-resolution PWM on a GPT timer pin, 1 to 5 kHz. Duty ' ...
                'resolution = 48 MHz / frequency: 48000 counts at 1 kHz, 9600 at 5 kHz. ' ...
                'The heater MOSFETs are driven straight from the pin, so a low frequency ' ...
                'keeps their switching losses small.' newline newline ...
                'Temperature Control: Heater 1 = D9, Heater 2 = D10, fan = D11. Only ' ...
                'one pin per GPT channel (GPT1 D2/D3/D11/D12, GPT3 D10/D13, GPT7 D8/D9, ' ...
                '...). Don''t use the same pin in a stock PWM block.' newline newline ...
                'Input: duty (clamped). Output (optional): counts per period. All ' ...
                'outputs go to 0 % when the model stops.'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            groups = matlab.system.display.Section('Title', 'Parameters', ...
                'PropertyList', {'Pin', 'DutyRange', 'Frequency', 'OutputCounts', 'SampleTime'});
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'PWM (Temperature Control)';
        end

        function updateBuildInfo(buildInfo, context)
            TCBlockBase.addDriver(buildInfo, context, 'MW_TCPWM');
        end
    end
end
