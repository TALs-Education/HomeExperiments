/* MotorControl timing pin for oscilloscope measurements, Uno R4 Minima. */
#ifndef MC_TIMINGPIN_H
#define MC_TIMINGPIN_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
void MC_TimingPin_Setup(uint8_T pin);
/* mode 0 = set high, 1 = set low, 2 = toggle */
void MC_TimingPin_Step(uint8_T pin, uint8_T mode);
#else
#define MC_TimingPin_Setup(p) ((void)0)
#define MC_TimingPin_Step(p, m) ((void)0)
#endif

#ifdef __cplusplus
}
#endif

#endif /* MC_TIMINGPIN_H */
