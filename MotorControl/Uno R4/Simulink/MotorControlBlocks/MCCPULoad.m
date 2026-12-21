classdef MCCPULoad < MCBlockBase
    % MCCPULoad CPU load of the model base-rate step (Uno R4 Minima).
    %
    %   Reads the SysTick counter that triggers every step of the Simulink
    %   Arduino scheduler. At the end of the step:
    %       load [%] = 100 * (ticks used so far) / (ticks per period)
    %   Resolution: one CPU clock (about 21 ns at 48 MHz).
    %
    %   The block must run LAST in the step: it has a high block priority in
    %   the library (Priority = 10000) and no inputs. It measures the base
    %   rate (single-tasking models, or the fastest task with multitasking).
    %
    %   Outputs: load (%) every step; optional peak (%) = maximum load of the
    %   last Peak window (s), updated once per window (sampled at the window
    %   period); optional step time (us).
    %   Runs on hardware only (generated code).

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %Output peak load over a window
        OutputPeak (1,1) logical = false;
        %Peak window (s): peak of the last window, updated once per window
        PeakWindow = 1;
        %Output step time (us)
        OutputTime (1,1) logical = false;
    end

    properties (Constant, Hidden)
        DriverName = 'MC_CPULoad';
        BlockTitle = 'CPU Load';
    end

    properties (Access = private)
        WinMax = single(0);     % maximum in the current window
        WinTime = single(0);    % time accumulated in the current window (s)
        PeakOut = single(0);    % peak of the last complete window
    end

    methods
        function obj = MCCPULoad(varargin)
            coder.allowpcode('plain');
            setProperties(obj, nargin, varargin{:});
        end

        function set.PeakWindow(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', 'positive', '<=', 3600}, '', 'Peak window');
            obj.PeakWindow = val;
        end
    end

    methods (Access = protected)
        function setupImpl(obj)
            obj.resetImpl();
            if coder.target('Rtw')
                coder.cinclude('MC_CPULoad.h');
            end
        end

        function resetImpl(obj)
            obj.WinMax = single(0);
            obj.WinTime = single(0);
            obj.PeakOut = single(0);
        end

        function varargout = stepImpl(obj)
            used = uint32(0);
            period = uint32(1);
            clk = uint32(48000000);
            if coder.target('Rtw')
                coder.ceval('MC_CPU_Read', coder.wref(used), coder.wref(period));
                clk = coder.ceval('MC_CPU_ClockHz');
            end
            load = single(100) * single(used) / single(period);
            % peak over a time window: the step period comes from SysTick
            if load > obj.WinMax
                obj.WinMax = load;
            end
            obj.WinTime = obj.WinTime + single(period) / single(clk);
            if obj.WinTime >= single(obj.PeakWindow)
                obj.PeakOut = obj.WinMax;          % peak of the last window
                obj.WinMax = single(0);
                obj.WinTime = obj.WinTime - single(obj.PeakWindow);
            end
            varargout{1} = load;
            k = 2;
            if obj.OutputPeak
                varargout{k} = obj.PeakOut;
                k = k + 1;
            end
            if obj.OutputTime
                varargout{k} = single(used) * (single(1e6) / single(clk));
            end
        end

        function n = getNumInputsImpl(~)
            n = 0;
        end

        function n = getNumOutputsImpl(obj)
            n = 1 + double(obj.OutputPeak) + double(obj.OutputTime);
        end

        function flag = isInactivePropertyImpl(obj, prop)
            flag = strcmp(prop, 'PeakWindow') && ~obj.OutputPeak;
        end

        function varargout = getOutputNamesImpl(obj)
            names = obj.outputLabels();
            varargout = names(1:nargout);
        end

        function varargout = getOutputSizeImpl(obj)
            varargout = repmat({[1 1]}, 1, obj.getNumOutputsImpl());
        end

        function varargout = getOutputDataTypeImpl(obj)
            varargout = repmat({'single'}, 1, obj.getNumOutputsImpl());
        end

        function varargout = isOutputComplexImpl(obj)
            varargout = repmat({false}, 1, obj.getNumOutputsImpl());
        end

        function varargout = isOutputFixedSizeImpl(obj)
            varargout = repmat({true}, 1, obj.getNumOutputsImpl());
        end

        function s = iconDetail(~)
            s = 'SysTick, run last';
        end

        function names = outputLabels(obj)
            names = {'load %'};
            if obj.OutputPeak
                names{end+1} = 'peak %';
            end
            if obj.OutputTime
                names{end+1} = 'us';
            end
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'CPU Load (MotorControl, Uno R4)', ...
                'Text', ['CPU load of the model step: time used in the step (from the SysTick ' ...
                'counter that starts it) divided by the step period, in %, every step.' newline ...
                'Optional: peak load of the last window (e.g. 1 s), updated once per window; ' ...
                'step time in us.' newline newline ...
                'Keep the block priority high (e.g. 10000) so it runs last in the step. ' ...
                'Measures the base rate.'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            groups = matlab.system.display.Section('Title', 'Parameters', ...
                'PropertyList', {'OutputPeak', 'PeakWindow', 'OutputTime', 'SampleTime'});
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'CPU Load (MotorControl)';
        end

        function updateBuildInfo(buildInfo, context)
            MCBlockBase.addDriver(buildInfo, context, 'MC_CPULoad');
        end
    end
end
