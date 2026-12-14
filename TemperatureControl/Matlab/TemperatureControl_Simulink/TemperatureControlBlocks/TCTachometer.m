classdef TCTachometer < TCBlockBase
    % TCTachometer Fan speed from the tachometer output, for the Temperature
    % Control board on the Arduino Uno R4 Minima.
    %
    %   Counts tach pulses with an interrupt on an interrupt-capable pin (D2
    %   on the Temperature Control board) and times them with micros(). Once
    %   per measurement window the speed is
    %       rpm = pulses in window / pulses per revolution
    %             / (time between the last pulse before and the last pulse
    %                in the window) * 60
    %   so it is timed edge to edge, without a +-1 pulse error. With no
    %   pulse during a whole window the output is 0. The output is held
    %   between window updates.
    %
    %   A longer window gives a smoother reading but a later one; at
    %   1000 rpm and 2 pulses/rev a 0.5 s window holds about 17 pulses.
    %
    %   Outputs: rpm (single), optional pulse count (uint32).
    %
    %   Runs on hardware only (generated code). In normal simulation the
    %   output is zero.

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %Pin
        Pin = 2;
        %Pulses per revolution
        PulsesPerRev = 2;
        %Measurement window (s)
        Window = 0.5;
        %Edge
        Edge = 'Falling';
        %Enable internal pull-up
        PullUp (1,1) logical = true;
        %Output pulse count
        OutputCount (1,1) logical = false;
    end

    properties (Constant, Hidden)
        DriverName = 'MW_TCTach';
        BlockTitle = 'Tachometer';
        EdgeSet = matlab.system.StringSet({'Falling', 'Rising'});
    end

    properties (Access = private)
        Index = uint8(255);
    end

    methods
        function obj = TCTachometer(varargin)
            coder.allowpcode('plain');
            setProperties(obj, nargin, varargin{:});
        end

        function set.Pin(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', 'nonnegative', '<=', 21}, '', 'Pin');
            obj.Pin = val;
        end

        function set.PulsesPerRev(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', 'positive'}, '', 'Pulses per revolution');
            obj.PulsesPerRev = val;
        end

        function set.Window(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', '>=', 0.01, '<=', 10}, '', 'Measurement window');
            obj.Window = val;
        end
    end

    methods (Access = protected)
        function setupImpl(obj)
            if coder.target('Rtw')
                coder.cinclude('MW_TCTach.h');
                idx = uint8(255);
                status = int32(0);
                edge = uint8(strcmp(obj.Edge, 'Rising'));
                status = coder.ceval('MW_TCTach_Setup', uint8(obj.Pin), ...
                    uint8(obj.PullUp), edge, coder.wref(idx));
                if status == 0
                    obj.Index = idx;
                end
            end
        end

        function varargout = stepImpl(obj)
            rate = single(0);
            count = uint32(0);
            if coder.target('Rtw')
                rate = coder.ceval('MW_TCTach_PulseRate', obj.Index, single(obj.Window));
                if obj.OutputCount
                    count = coder.ceval('MW_TCTach_Count', obj.Index);
                end
            end
            varargout{1} = rate * single(60 / obj.PulsesPerRev);
            if obj.OutputCount
                varargout{2} = count;
            end
        end

        function releaseImpl(~)
            if coder.target('Rtw')
                coder.ceval('MW_TCTach_Release');
            end
        end

        function n = getNumInputsImpl(~)
            n = 0;
        end

        function n = getNumOutputsImpl(obj)
            n = 1 + double(obj.OutputCount);
        end

        function [o1, o2] = getOutputNamesImpl(~)
            o1 = 'rpm';
            o2 = 'count';
        end

        function [s1, s2] = getOutputSizeImpl(~)
            s1 = [1 1];
            s2 = [1 1];
        end

        function [t1, t2] = getOutputDataTypeImpl(~)
            t1 = 'single';
            t2 = 'uint32';
        end

        function [c1, c2] = isOutputComplexImpl(~)
            c1 = false;
            c2 = false;
        end

        function [f1, f2] = isOutputFixedSizeImpl(~)
            f1 = true;
            f2 = true;
        end

        function s = iconDetail(obj)
            s = sprintf('D%d  %g p/rev  %g s', obj.Pin, obj.PulsesPerRev, obj.Window);
        end

        function names = outputLabels(obj)
            if obj.OutputCount
                names = {'rpm', 'count'};
            else
                names = {'rpm'};
            end
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'Tachometer (Temperature Control, Uno R4)', ...
                'Text', ['Fan speed in rpm from the tachometer pulses on an interrupt pin ' ...
                '(D2 on the Temperature Control board). Pulses are timed edge to edge ' ...
                'over each measurement window; the output is 0 when no pulse arrives ' ...
                'during a whole window, and is held between updates. PC fans give 2 ' ...
                'pulses per revolution.'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            groups = matlab.system.display.Section('Title', 'Parameters', ...
                'PropertyList', {'Pin', 'PulsesPerRev', 'Window', 'Edge', 'PullUp', ...
                'OutputCount', 'SampleTime'});
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'Tachometer (Temperature Control)';
        end

        function updateBuildInfo(buildInfo, context)
            TCBlockBase.addDriver(buildInfo, context, 'MW_TCTach');
        end
    end
end
