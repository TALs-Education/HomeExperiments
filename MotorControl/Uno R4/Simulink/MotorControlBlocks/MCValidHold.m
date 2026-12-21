classdef MCValidHold < matlab.System
    % MCValidHold Keeps only correct readings: check flag + last correct value.
    %
    %   Inputs:  value   reading (e.g. ToF distance)
    %            status  status code of the reading (e.g. ToF status)
    %   Outputs: check   1 if the current reading is correct, 0 if not
    %            value   the last correct reading (held while readings are
    %                    incorrect; Initial value until the first correct one)
    %
    %   A reading is correct when status == Valid status (0 for the VL53L4CX)
    %   and Minimum <= value <= Maximum.
    %
    %   Plain Simulink (no hardware driver): works in simulation and in
    %   generated code.

    %#codegen

    properties (Nontunable)
        %Valid status code
        ValidStatus = 0;
        %Minimum valid value
        MinValue = 0;
        %Maximum valid value
        MaxValue = 4000;
        %Initial output value
        InitialValue = 0;
    end

    properties (Access = private)
        Held
    end

    methods
        function obj = MCValidHold(varargin)
            setProperties(obj, nargin, varargin{:});
        end
    end

    methods (Access = protected)
        function validatePropertiesImpl(obj)
            if obj.MinValue > obj.MaxValue
                error('Minimum valid value must not be above the maximum.');
            end
        end

        function setupImpl(obj, value, ~)
            obj.Held = cast(obj.InitialValue, 'like', value);
        end

        function resetImpl(obj)
            obj.Held = cast(obj.InitialValue, 'like', obj.Held);
        end

        function [check, out] = stepImpl(obj, value, status)
            ok = (double(status) == obj.ValidStatus) && ...
                 (double(value) >= obj.MinValue) && (double(value) <= obj.MaxValue);
            if ok
                obj.Held = value;
            end
            check = ok;
            out = obj.Held;
        end

        function n = getNumInputsImpl(~)
            n = 2;
        end

        function n = getNumOutputsImpl(~)
            n = 2;
        end

        function [i1, i2] = getInputNamesImpl(~)
            i1 = 'value';
            i2 = 'status';
        end

        function [o1, o2] = getOutputNamesImpl(~)
            o1 = 'check';
            o2 = 'value';
        end

        function [s1, s2] = getOutputSizeImpl(~)
            s1 = [1 1];
            s2 = [1 1];
        end

        function [t1, t2] = getOutputDataTypeImpl(obj)
            t1 = 'boolean';
            t2 = propagatedInputDataType(obj, 1);
        end

        function [c1, c2] = isOutputComplexImpl(~)
            c1 = false;
            c2 = false;
        end

        function [f1, f2] = isOutputFixedSizeImpl(~)
            f1 = true;
            f2 = true;
        end

        function sts = getSampleTimeImpl(obj)
            sts = createSampleTime(obj, 'Type', 'Inherited');
        end

        function icon = getIconImpl(~)
            icon = sprintf('Valid Value\nHold');
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'Valid Value Hold (MotorControl)', ...
                'Text', ['Filters out incorrect readings. check = 1 when status equals the ' ...
                'valid status and Minimum <= value <= Maximum, else 0. value = the last ' ...
                'correct reading (held while readings are incorrect).' newline newline ...
                'ToF defaults: valid status 0, 0..4000 mm.'], ...
                'ShowSourceLink', false);
        end

        function simMode = getSimulateUsingImpl
            simMode = 'Interpreted execution';
        end
    end
end
