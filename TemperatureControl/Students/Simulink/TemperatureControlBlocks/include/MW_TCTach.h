/* Fan tachometer for the Temperature Control board on the Arduino Uno R4
 * Minima (Renesas RA4M1): counts tach pulses with an interrupt and measures
 * the speed from the time between the first and last pulse of a window. */
#ifndef MW_TCTACH_H
#define MW_TCTACH_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )

/* pin: interrupt-capable pin (D2 on the Temperature Control board).
 * pullup: 1 = INPUT_PULLUP (open-collector tach output).
 * edge: 0 = falling, 1 = rising.
 * Returns 0 on success, -1 on failure (too many instances, pin used twice,
 * or a pin without an interrupt). */
int MW_TCTach_Setup(uint8_T pin, uint8_T pullup, uint8_T edge, uint8_T *index);

/* Speed in pulses per second, updated once per window (windowSec), held in
 * between. 0 when no pulse arrived during a whole window. */
real32_T MW_TCTach_PulseRate(uint8_T index, real32_T windowSec);

/* Total pulse count since setup. */
uint32_T MW_TCTach_Count(uint8_T index);

void MW_TCTach_Release(void);

#else
#define MW_TCTach_Setup(p, u, e, i) (0)
#define MW_TCTach_PulseRate(i, w) (0.0f)
#define MW_TCTach_Count(i) (0U)
#define MW_TCTach_Release() ((void)0)
#endif

#ifdef __cplusplus
}
#endif

#define MW_TCTACH_MAX_INSTANCES 2

#endif /* MW_TCTACH_H */
