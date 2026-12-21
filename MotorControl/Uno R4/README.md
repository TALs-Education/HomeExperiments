# MotorControl experiment – student package (UNO R4 Minima)

Everything a group needs to start the motor-control topic projects. Read the guide first.

| File / folder | What it is |
|---|---|
| `MotorControl_Student_Guide.pdf` | The experiment guide: hardware, software setup, safety, basic requirements B1–B4, the topic catalogue, deliverables and grading |
| `MotorControl_Simulink.zip` | The Simulink package (the same files as `Simulink/`), as the guide's setup steps describe |
| `Simulink/` | `install_MotorControl_R4.m`, the MotorControl block library (`MotorControlBlocks/`) and the two examples |
| `Simulink/MotorControl_StudentTest_R4.slx` | Example 1: motor, potentiometer and LEDs at 500 Hz, CPU load |
| `Simulink/MotorControl_ToFTest_R4.slx` | Example 2: ToF sensor at 30 Hz with Valid Value Hold |
| `Simulink/build_*.m` | Scripts that rebuild the two examples from scratch |
| `Arduino/MotorControl_ShieldTest/` | Shield test sketch: LEDs, potentiometer, I2C scan, encoder and motor from the Serial Monitor |
| `Docs/` | Shield schematic, station photo, motor data and Pololu datasheets |
| `Development/` | Development and reference files for staff (see its README); not part of what students receive |

## Quick start

1. Install MATLAB R2026b with Simulink and the Simulink Support Package for Arduino Hardware.
2. Copy `Simulink/` (or unzip `MotorControl_Simulink.zip`) to a permanent folder, for example `Documents\MATLAB\MotorControl`.
3. In MATLAB, go to that folder and run `install_MotorControl_R4`.
4. Connect the board, open `MotorControl_StudentTest_R4.slx`, set the Motor Encoder gear ratio to the one written on your board, and click **Hardware > Monitor & Tune**.

The motor stops at the end of every run, on Stop, and when the PC disconnects. Keep hands and cables away from the wheel while the motor runs.

## Notes

- The station is closed: the output shaft carries a small plastic wheel and no load can be added. Topics that need a load emulate it in the model (see the guide).
- Third-party code: `Simulink/MotorControlBlocks/thirdparty/vl53l4cx` is STMicroelectronics' VL53L4CX driver under its own licence (`LICENSE.md` there).
