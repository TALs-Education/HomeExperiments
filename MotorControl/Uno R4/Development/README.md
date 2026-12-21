# Development (staff only)

Two internal tools that are not part of the student package.

| Folder / file | Contents |
|---|---|
| `EncoderEstimator/` | **Encoder Estimator** Simulink block: event-driven speed and angle observer (motor-model prediction every step, correction at every encoder edge with cycle-counter time stamps) with online calibration of the uneven edge spacing. Run `createEncoderEstimatorLibrary` to build `MotorControlResearchBlocks.slx`; it needs `../../Simulink/MotorControlBlocks` (added by the function). Wire the Motor Driver's applied-voltage output to its V input; it replaces the Motor Encoder block (same pins D2/D3). |
| `Arduino/FastLoop/` | **FastLoop** sketch: timer-interrupt control loop from 50 Hz to 20 kHz, speed PI or position PID, several speed estimators side by side, binary log stream, motor stop at run end, on X, on port close, after a host-silence watchdog and after 8 s. |
| `tools/fastloop.py` | PC interface for FastLoop: set parameters, run a profile, save the log as .mat (`python fastloop.py COM3 run out.mat mode=0 fs=5000 est=3`). |
| `tools/fastloop_upload.ps1`, `tools/r4serial.py` | Build and upload FastLoop through the bootloader (1200-baud touch + dfu-util); serial reset/send/read helper. |

The Encoder Estimator is the reference solution of a research topic: do not hand it to students.
