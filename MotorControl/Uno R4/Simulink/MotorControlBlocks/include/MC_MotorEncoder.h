/* MotorControl encoder: count + velocity from pulse timing (Uno R4 Minima).
 * Adapted from MW_EncoderVelocity (HexaMotor V03). */
#ifndef MC_MOTORENCODER_H
#define MC_MOTORENCODER_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )

/* edgeMode: 1 = A rising (1x), 2 = A both edges (2x), 4 = A and B both edges (4x)
 * window:   moving-average length in edge intervals (1..MC_ENC_MAX_WINDOW)
 * timeoutUs: no edge for this long -> velocity 0 and the average restarts
 * decay:    1 = while waiting for the next edge, bound the rate by the elapsed time
 * decayTol: decay starts when elapsed > decayTol * average interval (>= 1)
 * maxWindowUs: 0 = fixed window of N intervals; > 0 = newest intervals spanning
 *           at most this time, at least one full cycle, whole cycles only
 * anchorTau: 0 = off; > 0 = output integral follows the edge count [s]
 * filtTau:  0 = off; > 0 = first-order low-pass on the output [s]
 * reverse:  1 = count and velocity sign inverted
 * timeBase: 0 = micros() time stamps, 1 = 48 MHz cycle counter (DWT)
 * highPriority: 1 = edge interrupts at priority 8 (above USB 12)
 * Returns 0 on success, -1 on failure (too many instances, bad pins). */
int MC_Enc_Setup(uint8_T pinA, uint8_T pinB, uint8_T edgeMode, uint8_T window,
                 uint32_T timeoutUs, uint8_T decay, real32_T decayTol,
                 uint32_T maxWindowUs, real32_T anchorTau, real32_T filtTau,
                 uint8_T reverse, uint8_T timeBase, uint8_T highPriority, uint8_T *index);

/* Signed edge rate in edges/second; *count = accumulated edge count. */
real32_T MC_Enc_Read(uint8_T index, int32_T *count);

/* Last edge, for analysis: time since the first call [s]; *countAtEdge = count after it. */
real32_T MC_Enc_LastEdge(uint8_T index, int32_T *countAtEdge);

void MC_Enc_Release(void);

#else
#define MC_Enc_LastEdge(i, c) (0.0f)
/* Rapid accelerator / MEX: stubs */
#define MC_Enc_Setup(a, b, m, w, t, d, dt, mw, at, ft, r, tb, hp, i) (0)
#define MC_Enc_Read(i, c) (0.0f)
#define MC_Enc_Release() ((void)0)
#endif

#ifdef __cplusplus
}
#endif

#define MC_ENC_MAX_WINDOW    48
#define MC_ENC_MAX_INSTANCES 4

#endif /* MC_MOTORENCODER_H */
