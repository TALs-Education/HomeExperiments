/* High-resolution, low-frequency PWM for the Temperature Control board on the
 * Arduino Uno R4 Minima (Renesas RA4M1). Adapted from MW_R4PWM of the
 * HexaMotor V03 blocks. */
#ifndef MW_TCPWM_H
#define MW_TCPWM_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )

/* Starts PWM on a GPT pin at freqHz (500 Hz - 50 kHz) with 0 % duty.
 * Returns 0 on success, -1 on failure (too many instances, pin without a
 * GPT output, GPT channel already used by another block, or a frequency
 * outside 500 Hz - 50 kHz). */
int MW_TCPWM_Setup(uint8_T pin, real32_T freqHz, uint8_T *index);

/* duty: 0..1 (clamped). Resolution is one timer count. */
void MW_TCPWM_SetDuty(uint8_T index, real32_T duty);

/* Timer counts per period (duty resolution) of an instance; 0 if not set up. */
uint32_T MW_TCPWM_PeriodCounts(uint8_T index);

/* Sets every output to 0 % and stops the timers. */
void MW_TCPWM_Release(void);

#else
#define MW_TCPWM_Setup(p, f, i) (0)
#define MW_TCPWM_SetDuty(i, d) ((void)0)
#define MW_TCPWM_PeriodCounts(i) (0U)
#define MW_TCPWM_Release() ((void)0)
#endif

#ifdef __cplusplus
}
#endif

#define MW_TCPWM_MAX_INSTANCES 4
#define MW_TCPWM_MIN_FREQ_HZ 500.0f
#define MW_TCPWM_MAX_FREQ_HZ 50000.0f

#endif /* MW_TCPWM_H */
