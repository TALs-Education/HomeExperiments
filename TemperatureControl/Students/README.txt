Temperature Control Experiment - student files
==============================================

Contents
  Temperature Control Experiment - Topic Projects.pdf   the lab guide (topics, hardware, safety, appendices)
  Simulink\install_TemperatureControl.m                 run once: sets the MATLAB path and builds the block library
  Simulink\TC_LogModel.slx                              hardware test model: reads and logs all sensors, steps the
                                                         heaters, over-temperature cutoff; start every model from a copy
  Simulink\TemperatureControlBlocks\                    the block library (Analog Input, PWM 500 Hz - 50 kHz,
                                                         Tachometer) and its drivers
  Simulink\getLatestRunFromSDI.m, plot_TC_Log.m         helpers: fetch the last Monitor & Tune run and plot / save it

Setup (MATLAB R2026b)
  1. Install the Simulink Support Package for Arduino Hardware
     (Home > Add-Ons > Get Hardware Support Packages).
  2. In MATLAB, go to the Simulink folder and run:   install_TemperatureControl
  3. Connect the board (Arduino UNO R4 Minima), open TC_LogModel.slx and check
     Hardware > Hardware Settings: board = Arduino Uno R4 Minima.
  4. Hardware > Monitor & Tune builds, downloads and runs the model on the board.
     Afterwards:   out = getLatestRunFromSDI();  plot_TC_Log(out)

Keep the over-temperature cutoff in every model. See the Safety section of the guide.
