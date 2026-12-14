classdef TCAnalogInput < TCBlockBase
    % TCAnalogInput Averaged analog input for the Temperature Control board.
    %
    %   Reads an analog pin of the Arduino Uno R4 Minima at 10, 12 or 14 bits,
    %   averages several conversions per sample, and outputs counts, volts or
    %   the MCP9701A temperature in degC:
    %       V = counts / (2^bits - 1) * Vref
    %       T = (V - V0) / Tc          (MCP9701A: V0 = 0.400 V, Tc = 0.0195 V/degC)
    %
    %   Defaults match the Temperature Control main board V01: external
    %   reference (3.3 V on AREF), 14 bits, 16 conversions per sample,
    %   temperature output.
    %
    %   The ADC reference is one setting for the whole board: all analog
    %   input blocks in a model must use the same one (the first block's
    %   setting is kept). It also applies to stock Analog Input blocks.
    %
    %   Adapted from R4AnalogInput of the HexaMotor V03 blocks
    %   (TALs-Education/HexaMotor).
    %
    %   Runs on hardware only (generated code). In normal simulation the
    %   output is zero.

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %Pin
        Pin = 'A1';
        %Reference
        Reference = 'External (AREF pin)';
        %Reference voltage (V)
        ReferenceVoltage = 3.3;
        %Resolution
        Resolution = '14 bits';
        %Conversions averaged per sample
        Averaging = 16;
        %Output
        OutputType = 'Temperature (degC)';
        %Sensor offset V0 (V)
        SensorOffset = 0.400;
        %Sensor slope Tc (V/degC)
        SensorSlope = 0.0195;
    end

    properties (Constant, Hidden)
        DriverName = 'MW_TCAnalogIn';
        BlockTitle = 'Analog Input';
        PinSet = matlab.system.StringSet({'A0', 'A1', 'A2', 'A3', 'A4', 'A5'});
        ReferenceSet = matlab.system.StringSet({'External (AREF pin)', ...
            'Default (AVCC, 5 V)', 'Internal 1.43 V'});
        ResolutionSet = matlab.system.StringSet({'10 bits', '12 bits', '14 bits'});
        OutputTypeSet = matlab.system.StringSet({'Temperature (degC)', 'Voltage', 'Counts'});
    end

    methods
        function obj = TCAnalogInput(varargin)
            coder.allowpcode('plain');
            setProperties(obj, nargin, varargin{:});
        end

        function set.ReferenceVoltage(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', 'positive', '<=', 5.5}, '', 'Reference voltage');
            obj.ReferenceVoltage = val;
        end

        function set.Averaging(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', '>=', 1, '<=', 64}, '', 'Conversions averaged per sample');
            obj.Averaging = val;
        end

        function set.SensorSlope(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', 'positive'}, '', 'Sensor slope');
            obj.SensorSlope = val;
        end

        function set.SensorOffset(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite'}, '', 'Sensor offset');
            obj.SensorOffset = val;
        end
    end

    methods (Access = protected)
        function setupImpl(obj)
            if coder.target('Rtw')
                coder.cinclude('MW_TCAnalogIn.h');
                coder.ceval('MW_TCAnalogIn_Setup', obj.pinNumber(), obj.refCode());
            end
        end

        function y = stepImpl(obj)
            raw = single(0);
            if coder.target('Rtw')
                raw = coder.ceval('MW_TCAnalogIn_Read', obj.pinNumber(), obj.bits(), ...
                    uint8(obj.Averaging));
            end
            switch obj.OutputType
                case 'Counts'
                    y = raw;
                case 'Voltage'
                    y = raw * single(obj.voltsPerCount());
                otherwise
                    v = raw * single(obj.voltsPerCount());
                    y = (v - single(obj.SensorOffset)) / single(obj.SensorSlope);
            end
        end

        function n = getNumInputsImpl(~)
            n = 0;
        end

        function n = getNumOutputsImpl(~)
            n = 1;
        end

        function name = getOutputNamesImpl(obj)
            switch obj.OutputType
                case 'Counts'
                    name = 'counts';
                case 'Voltage'
                    name = 'V';
                otherwise
                    name = 'degC';
            end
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

        function flag = isInactivePropertyImpl(obj, prop)
            switch prop
                case 'ReferenceVoltage'
                    flag = strcmp(obj.OutputType, 'Counts') || obj.refCode() >= 2;
                case {'SensorOffset', 'SensorSlope'}
                    flag = ~strcmp(obj.OutputType, 'Temperature (degC)');
                otherwise
                    flag = false;
            end
        end

        function s = iconDetail(obj)
            switch obj.refCode()
                case 0
                    r = 'AVCC';
                case 1
                    r = sprintf('AREF %.2g V', obj.ReferenceVoltage);
                otherwise
                    r = 'IVREF';
            end
            s = sprintf('%s  %s  %db x%d', obj.Pin, r, obj.bits(), obj.Averaging);
        end

        function names = outputLabels(obj)
            names = {obj.getOutputNamesImpl()};
        end
    end

    methods (Access = private)
        function p = pinNumber(obj)
            % A0..A5 are pins 14..19 on the Uno R4
            p = uint8(14 + (double(obj.Pin(2)) - double('0')));
        end

        function r = refCode(obj)
            switch obj.Reference
                case 'External (AREF pin)'
                    r = uint8(1);
                case 'Internal 1.43 V'
                    r = uint8(2);
                otherwise
                    r = uint8(0);
            end
        end

        function v = voltsPerCount(obj)
            if obj.refCode() == 2
                vref = 1.43;   % RA4M1 IVREF, nominal (measured 1.43-1.46 V)
            else
                vref = obj.ReferenceVoltage;
            end
            v = vref / (2^double(obj.bits()) - 1);
        end

        function b = bits(obj)
            switch obj.Resolution
                case '10 bits'
                    b = uint8(10);
                case '12 bits'
                    b = uint8(12);
                otherwise
                    b = uint8(14);
            end
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'Analog Input (Temperature Control, Uno R4)', ...
                'Text', ['Reads an analog pin at 10, 12 or 14 bits, averages several ' ...
                'conversions per sample and outputs counts, volts or the MCP9701A ' ...
                'temperature T = (V - V0)/Tc in degC. The Temperature Control board has ' ...
                '3.3 V on AREF: use External with a reference voltage of 3.3 V. The ' ...
                'reference is one setting for the whole board, so all analog input ' ...
                'blocks in a model must use the same one.' newline newline ...
                'Pins: A0 ambient, A1-A5 Beam 1-5.'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            groups = [ ...
                matlab.system.display.Section('Title', 'ADC', ...
                'PropertyList', {'Pin', 'Reference', 'ReferenceVoltage', 'Resolution', ...
                'Averaging', 'SampleTime'}), ...
                matlab.system.display.Section('Title', 'Output', ...
                'PropertyList', {'OutputType', 'SensorOffset', 'SensorSlope'})];
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'Analog Input (Temperature Control)';
        end

        function updateBuildInfo(buildInfo, context)
            TCBlockBase.addDriver(buildInfo, context, 'MW_TCAnalogIn');
        end
    end
end
