/* MotorControl Encoder Estimator (Uno R4 Minima): event-driven speed/angle observer.
 * See MC_EncEst.cpp. One instance per model. */
#ifndef MC_ENCEST_H
#define MC_ENCEST_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

int MC_EncEst_Setup(uint8_T pinA, uint8_T pinB, uint8_T reverse, real32_T radPerCount,
                    real32_T alpha, real32_T beta, uint8_T useModel, real32_T kw,
                    real32_T tau, real32_T vc, uint8_T learnCal, real32_T calRate,
                    const real32_T *calTable, real32_T stallTime);

void MC_EncEst_Step(real32_T vApplied, real32_T *wObs, real32_T *thObs, real32_T *wT1,
                    real32_T *wT12, int32_T *ticks, real32_T *edgeTime, int32_T *edgeIndex,
                    real32_T *calSpread);

void MC_EncEst_Release(void);

#ifdef __cplusplus
}
#endif

#endif
