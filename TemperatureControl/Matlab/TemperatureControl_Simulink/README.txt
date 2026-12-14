Temperature Control - Simulink setup (MATLAB R2026b, Arduino UNO R4 Minima)

1. Install "Simulink Support Package for Arduino Hardware" (Home > Add-Ons > Get Hardware Support Packages).
2. Unzip this folder somewhere permanent (not Downloads); keep TemperatureControlBlocks next to install_TemperatureControl.m.
3. In MATLAB, cd to this folder and run:  install_TemperatureControl
   It adds the folder and TemperatureControlBlocks to the path, saves the path and builds the block library.
4. Connect the board by USB, open TC_LogModel.slx, and in Hardware > Hardware Settings check Hardware board = Arduino Uno R4 Minima.
5. Hardware tab > Monitor & Tune. The model builds, downloads and runs for 400 s:
   Heater 1 = 40% from 20 s, Heater 2 = 40% from 200 s, fan off, latched cutoff at 90 C.
6. After the run:  out = getLatestRunFromSDI;  plot_TC_Log(out)

Blocks for your own models: Library Browser > Temperature Control (Uno R4 Minima).
Logged signals: T_degC [ambient, beam1..beam5] (C), duty_pct [H1 H2 fan] (%), cutoff (0/1), fan_rpm.
