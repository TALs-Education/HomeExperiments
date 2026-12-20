function plot_TC_Log(out, resDir)
% PLOT_TC_LOG Plots the logged signals of TC_LogModel and saves the figure
%   (PNG) and the data (CSV).
%   plot_TC_Log(out)          out = output of sim(TC_LogModel)
%   plot_TC_Log(out, resDir)  also saves TC_LogDemo.png and TC_LogDemo.csv

if nargin < 2, resDir = ''; end
ls = out.logsout;
T  = ls.get('T_degC').Values;
D  = ls.get('duty_pct').Values;
R  = ls.get('fan_rpm').Values;
t  = T.Time;
Tv = squeeze(T.Data);  if size(Tv, 1) ~= numel(t), Tv = Tv.'; end
Dv = squeeze(D.Data);  if size(Dv, 1) ~= numel(D.Time), Dv = Dv.'; end

fig = figure('Color', 'w', 'Position', [100 100 1000 700]);
tl = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, 'Temperature Control – step response of Heater 1 and Heater 2', 'FontWeight', 'bold');

ax1 = nexttile(tl);
plot(ax1, t, Tv, 'LineWidth', 1.4);
grid(ax1, 'on'); box(ax1, 'on');
ylabel(ax1, 'Temperature (°C)');
title(ax1, 'Sensor temperatures');
legend(ax1, {'Ambient', 'Beam 1', 'Beam 2', 'Beam 3', 'Beam 4', 'Beam 5'}, ...
    'Location', 'northwest');

ax2 = nexttile(tl);
c = lines(7);
yyaxis(ax2, 'left');
stairs(ax2, D.Time, Dv(:, 1), '-', 'LineWidth', 1.6, 'Color', c(2, :)); hold(ax2, 'on');
stairs(ax2, D.Time, Dv(:, 2), '--', 'LineWidth', 1.6, 'Color', c(6, :));
stairs(ax2, D.Time, Dv(:, 3), ':', 'LineWidth', 1.6, 'Color', [0.3 0.3 0.3]);
ylabel(ax2, 'Duty (%)'); ylim(ax2, [-5 105]);
ax2.YColor = [0 0 0];
yyaxis(ax2, 'right');
rpm = double(squeeze(R.Data));
plot(ax2, R.Time, rpm, '-', 'LineWidth', 1, 'Color', c(5, :));
ylabel(ax2, 'Fan speed (rpm)');
ylim(ax2, [0 max(1000, 1.1 * max(rpm))]);
ax2.YColor = c(5, :);
grid(ax2, 'on'); box(ax2, 'on');
xlabel(ax2, 'Time (s)');
title(ax2, 'Actuator commands and fan speed');
legend(ax2, {'Heater 1 duty', 'Heater 2 duty', 'Fan duty', 'Fan speed'}, 'Location', 'northwest');
linkaxes([ax1 ax2], 'x'); xlim(ax1, [t(1) t(end)]);

if ~isempty(resDir)
    exportgraphics(fig, fullfile(resDir, 'TC_LogDemo.png'), 'Resolution', 150);
    tbl = array2table([t Tv Dv(1:numel(t), :) double(squeeze(R.Data(1:numel(t))))], ...
        'VariableNames', {'t_s', 'ambient_c', 'beam1_c', 'beam2_c', 'beam3_c', 'beam4_c', ...
        'beam5_c', 'heater1_pct', 'heater2_pct', 'fan_pct', 'fan_rpm'});
    writetable(tbl, fullfile(resDir, 'TC_LogDemo.csv'));
    fprintf('Saved TC_LogDemo.png and TC_LogDemo.csv in %s\n', resDir);
end
end
