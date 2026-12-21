classdef MCToF < MCBlockBase
    % MCToF VL53L4CX time-of-flight distance sensor (MotorControl shield, Uno R4).
    %
    %   Continuous ranging over I2C (A4/A5 = SDA/SCL, through the PCB level
    %   shifter). Each step checks whether a new measurement is ready
    %   (non-blocking); if so it is read and the next one started.
    %
    %   Outputs:
    %     distance  single  nearest valid target (RangeStatus 0) in mm or m;
    %                       without a valid target the first target, or 0
    %     status    uint8   VL53L4CX RangeStatus of that target:
    %                       0 = valid, 1..14 = warnings/errors (e.g. 4 phase
    %                       out of bounds / wrap-around, 7 = wrapped target),
    %                       255 = no target or sensor not found
    %     new       boolean 1 when the values are a new measurement
    %     objects   uint8   number of targets found (optional)
    %   Use the Valid Value Hold block to keep only correct readings.
    %
    %   Rate: 30 Hz by default (sample time 1/30 s, sensor timing budget set
    %   from the sample time). A read takes about 5.5 ms on the R4 (histogram
    %   processing), so in a fast model (e.g. 500 Hz) run this block at a
    %   multiple of the base step (0.034 s) with multitasking enabled.
    %
    %   Uses the STMicroelectronics VL53L4CX library (thirdparty, BSD-3) and
    %   the Arduino Wire library. Don't use the stock I2C blocks in the same
    %   model. Runs on hardware only (generated code).

    %#codegen
    %#ok<*EMCA>

    properties (Nontunable)
        %Output units
        Units = 'mm';
        %Sensor timing budget (ms), 0 = from the sample time
        TimingBudget = 0;
        %I2C address (7-bit)
        Address = 41;            % 0x29
        %I2C clock (Hz)
        I2CClock = 400000;
        %Output number of targets
        OutputObjects (1,1) logical = false;
    end

    properties (Constant, Hidden)
        DriverName = 'MC_ToF';
        BlockTitle = 'ToF VL53L4CX';
        UnitsSet = matlab.system.StringSet({'mm', 'm'});
    end

    methods
        function obj = MCToF(varargin)
            coder.allowpcode('plain');
            % 30 Hz default: set on the library block (SampleTime = 1/30)
            setProperties(obj, nargin, varargin{:});
        end

        function set.TimingBudget(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'real', 'finite', '>=', 0, '<=', 1000}, '', 'Timing budget');
            obj.TimingBudget = val;
        end

        function set.Address(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', '>=', 8, '<=', 119}, '', 'I2C address');
            obj.Address = val;
        end

        function set.I2CClock(obj, val)
            validateattributes(val, {'numeric'}, ...
                {'scalar', 'integer', '>=', 10000, '<=', 1000000}, '', 'I2C clock');
            obj.I2CClock = val;
        end
    end

    methods (Access = protected)
        function setupImpl(obj)
            if coder.target('Rtw')
                coder.cinclude('MC_ToF.h');
                coder.ceval('MC_ToF_Setup', uint8(2 * obj.Address), ...
                    uint32(obj.budgetUs()), uint32(obj.I2CClock));
            end
        end

        function varargout = stepImpl(obj)
            d = single(0);
            st = uint8(255);
            nobj = uint8(0);
            isNew = uint8(0);
            if coder.target('Rtw')
                isNew = coder.ceval('MC_ToF_Read', coder.wref(d), coder.wref(st), coder.wref(nobj));
            end
            if strcmp(obj.Units, 'm')
                d = d / single(1000);
            end
            varargout{1} = d;
            varargout{2} = st;
            varargout{3} = isNew ~= 0;
            if obj.OutputObjects
                varargout{4} = nobj;
            end
        end

        function releaseImpl(~)
            if coder.target('Rtw')
                coder.ceval('MC_ToF_Release');
            end
        end

        function n = getNumInputsImpl(~)
            n = 0;
        end

        function n = getNumOutputsImpl(obj)
            n = 3 + double(obj.OutputObjects);
        end

        function varargout = getOutputNamesImpl(obj)
            names = obj.outputLabels();
            varargout = names(1:nargout);
        end

        function varargout = getOutputSizeImpl(obj)
            varargout = repmat({[1 1]}, 1, obj.getNumOutputsImpl());
        end

        function varargout = getOutputDataTypeImpl(obj)
            t = {'single', 'uint8', 'boolean', 'uint8'};
            varargout = t(1:obj.getNumOutputsImpl());
        end

        function varargout = isOutputComplexImpl(obj)
            varargout = repmat({false}, 1, obj.getNumOutputsImpl());
        end

        function varargout = isOutputFixedSizeImpl(obj)
            varargout = repmat({true}, 1, obj.getNumOutputsImpl());
        end

        function s = iconDetail(obj)
            if obj.SampleTime > 0
                r = sprintf('%.3g Hz', 1 / obj.SampleTime);
            else
                r = 'inherited';
            end
            s = sprintf('I2C 0x%02X  %s  %s', obj.Address, r, obj.Units);
        end

        function names = outputLabels(obj)
            names = {obj.Units, 'status', 'new'};
            if obj.OutputObjects
                names{end+1} = 'objects';
            end
        end
    end

    methods (Access = private)
        function us = budgetUs(obj)
            % Timing budget: from the parameter, or the sample time minus 1 ms
            % (measured overhead about 0.3 ms), limited to 10..1000 ms.
            if obj.TimingBudget > 0
                ms = obj.TimingBudget;
            elseif obj.SampleTime > 0
                ms = obj.SampleTime * 1000 - 1;
            else
                ms = 33;
            end
            us = round(min(max(ms, 10), 1000) * 1000);
        end
    end

    methods (Static, Access = protected)
        function header = getHeaderImpl
            header = matlab.system.display.Header(mfilename('class'), ...
                'Title', 'ToF distance VL53L4CX (MotorControl, Uno R4)', ...
                'Text', ['Time-of-flight distance sensor on I2C (A4/A5). Outputs the nearest ' ...
                'valid target distance, its range status (0 = valid, 255 = no target) and a ' ...
                'new-data flag. Use Valid Value Hold to keep only correct readings.' newline newline ...
                'Default 30 Hz (sample time 1/30 s); the sensor timing budget follows the ' ...
                'sample time. A read takes about 5.5 ms: in a fast model, use a sample time ' ...
                'that is a multiple of the base step (e.g. 0.034 s at 500 Hz) and enable ' ...
                'multitasking.' newline newline ...
                'Don''t use the stock Arduino I2C blocks in the same model.'], ...
                'ShowSourceLink', false);
        end

        function groups = getPropertyGroupsImpl
            groups = matlab.system.display.Section('Title', 'Parameters', ...
                'PropertyList', {'Units', 'SampleTime', 'TimingBudget', 'Address', ...
                'I2CClock', 'OutputObjects'});
        end
    end

    methods (Static)
        function name = getDescriptiveName(~)
            name = 'ToF VL53L4CX (MotorControl)';
        end

        function updateBuildInfo(buildInfo, context)
            if ~context.isCodeGenTarget('rtw')
                return;
            end
            MCBlockBase.addDriver(buildInfo, context, 'MC_ToF');
            rootDir = fileparts(mfilename('fullpath'));
            % VL53L4CX library (STMicroelectronics, BSD-3-Clause)
            vlDir = fullfile(rootDir, 'thirdparty', 'vl53l4cx');
            addIncludePaths(buildInfo, vlDir);
            if isequal(get_param(buildInfo.ModelName, 'SystemTargetFile'), 'ert.tlc')
                f = dir(fullfile(vlDir, '*.cpp'));
                addSourcePaths(buildInfo, vlDir);
                addSourceFiles(buildInfo, {f.name}, vlDir, 'BlockModules');
                % Arduino Wire library of the Renesas core in the support package
                wireDir = MCToF.wireDir();
                addIncludePaths(buildInfo, wireDir);
                addSourcePaths(buildInfo, wireDir);
                addSourceFiles(buildInfo, 'Wire.cpp', wireDir, 'BlockModules');
            end
        end
    end

    methods (Static, Hidden)
        function d = wireDir()
            % libraries/Wire of the newest renesas_uno core installed by the
            % Arduino support package.
            base = fullfile(matlabshared.supportpkg.getSupportPackageRoot, ...
                'aCLI', 'data', 'packages', 'arduino', 'hardware', 'renesas_uno');
            v = dir(base);
            v = v([v.isdir] & ~startsWith({v.name}, '.'));
            if isempty(v)
                error('MCToF:noCore', 'Arduino Renesas core not found in %s.', base);
            end
            [~, k] = max(cellfun(@(s) sum(sscanf(s, '%d.%d.%d') .* [1e6; 1e3; 1]), {v.name}));
            d = fullfile(base, v(k).name, 'libraries', 'Wire');
        end
    end
end
