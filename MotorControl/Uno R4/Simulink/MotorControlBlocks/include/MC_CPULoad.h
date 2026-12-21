/* MotorControl CPU load of the model step, Uno R4 Minima (SysTick based). */
#ifndef MC_CPULOAD_H
#define MC_CPULOAD_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )

/* Time used in the current base-rate step so far, from the SysTick counter
 * that starts each step: *usedTicks (CPU clock ticks), *periodTicks (ticks per
 * SysTick period). Call it as the last block of the step. */
void MC_CPU_Read(uint32_T *usedTicks, uint32_T *periodTicks);

/* CPU clock in Hz (SystemCoreClock). */
uint32_T MC_CPU_ClockHz(void);

#else
#define MC_CPU_Read(u, p) do { *(u) = 0U; *(p) = 1U; } while (0)
#define MC_CPU_ClockHz() (48000000U)
#endif

#ifdef __cplusplus
}
#endif

#endif /* MC_CPULOAD_H */
