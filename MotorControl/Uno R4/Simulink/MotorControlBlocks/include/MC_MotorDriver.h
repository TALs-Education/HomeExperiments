/* MotorControl DRV8838 motor driver (PWM on EN + PHASE pin), Uno R4 Minima. */
#ifndef MC_MOTORDRIVER_H
#define MC_MOTORDRIVER_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )

/* PWM (EN) on a GPT pin at freqHz, PHASE as a digital output. Starts stopped
 * (duty 0, PHASE low). stopOnDisconnect = 1: the motor stops (latched) when
 * the USB serial host drops DTR (PC / Simulink disconnected).
 * Returns 0 on success, -1 on failure (see MC_PWM_Setup). */
int MC_Motor_Setup(uint8_T pwmPin, uint8_T phasePin, real32_T freqHz,
                   uint8_T stopOnDisconnect, uint8_T *index);

/* duty 0..1 on EN, phaseHigh selects the direction.
 * Returns 1 if the command was applied, 0 if the motor is held stopped. */
uint8_T MC_Motor_Set(uint8_T index, real32_T duty, uint8_T phaseHigh);

/* Stops all motors (duty 0, PHASE low) and releases the timers. */
void MC_Motor_Release(void);

#else
#define MC_Motor_Setup(p, ph, f, s, i) (0)
#define MC_Motor_Set(i, d, ph) (1U)
#define MC_Motor_Release() ((void)0)
#endif

#ifdef __cplusplus
}
#endif

#define MC_MOTOR_MAX_INSTANCES 2

#endif /* MC_MOTORDRIVER_H */
