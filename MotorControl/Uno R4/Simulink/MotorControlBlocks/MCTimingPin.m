classdef MCTimingPin < MCBlockBase
    % MCTimingPin Marks the model step on a digital pin for an oscilloscope.
    %
    %   Mode 'High at step start' (block priority -10000, runs first) and
    %   'Low at step end' (priority 20000, runs last), on the same pin, give a
    %   pulse per step: rising-edge period = real step period (jitter, drift),
    %   pulse width = time the model code takes. 'Toggle' gives a square wave
    %   at half the step rate (period stability only).
    %   Default pin D13 (on-board LED). Fast register writes (~50 ns).
    %   No inputs or outputs; runs on hardware only.

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %Pin
        Pin = 13;
        %Mode
        Mode = 'Toggle';
    end

    properties (Constant, Hidden)
        DriverName = 'MC_TimingPin';
        BlockTitle = 'Timing Pin';
        ModeSet = matlab.system.StringSet({'High at step start', 'Low at step end', 'Toggle'});
    end

    methods
        function obj = MCTimingPin(varargin)
            coder.allowpcode('plain');
            setProperties(obj, nargin, varargin{:});
        end

        function set.Pin(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', 'nonnegative', '<=', 255}, '', 'Pin');
            obj.Pin = val;
        end
    end

    methods (Access = protected)
        function setupImpl(obj)
            if coder.target('Rtw')
                coder.cinclude('MC_TimingPin.h');
                coder.ceval('MC_TimingPin_Setup', uint8(obj.Pin));
            end
        end

        function stepImpl(obj)
            if coder.target('Rtw')
                coder.ceval('MC_TimingPin_Step', uint8(obj.Pin), uint8(obj.modeCode()));
            end
        end

        function n = getNumInputsImpl(~)
            n = 0;
        end

        function n = getNumOutputsImpl(~)
            n = 0;
        end

        function s = iconDetail(obj)
            s = sprintf('D%d  %s', obj.Pin, obj.Mode);
        end
    end

    methods (Access = private)
        function m = modeCode(obj)
            switch obj.Mode
                case 'High at step start'
                    m = 0;
                case 'Low at step end'
                    m = 1;
                otherwise
                    m = 2;
            end
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'Timing Pin (MotorControl, Uno R4)', ...
                'Text', ['Marks the model step on a digital pin for an oscilloscope. Use two ' ...
                'blocks on one pin: High at step start (priority -10000) and Low at step end ' ...
                '(priority 20000): the period of the rising edges is the real step period, ' ...
                'the pulse width the model execution time. Toggle: square wave at half the ' ...
                'step rate. Default pin D13 (on-board LED).'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            groups = matlab.system.display.Section('Title', 'Parameters', ...
                'PropertyList', {'Pin', 'Mode', 'SampleTime'});
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'Timing Pin (MotorControl)';
        end

        function updateBuildInfo(buildInfo, context)
            MCBlockBase.addDriver(buildInfo, context, 'MC_TimingPin');
        end
    end
end
