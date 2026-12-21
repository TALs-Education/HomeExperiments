/* MotorControl VL53L4CX time-of-flight distance sensor (I2C), Uno R4 Minima. */
#ifndef MC_TOF_H
#define MC_TOF_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )

/* Starts the sensor in continuous ranging with the given timing budget [us].
 * addr8: 8-bit I2C address (0x52 = default 0x29). The address is not changed:
 * on the MotorControl PCB XSHUT is tied high, so a changed address would stay
 * until the board is power-cycled.
 * Returns 0 on success, otherwise the VL53L4CX error code (sensor missing,
 * I2C problem). On failure the outputs stay at "no target". */
int MC_ToF_Setup(uint8_T addr8, uint32_T timingBudgetUs, uint32_T i2cClockHz);

/* Non-blocking read. If a new measurement is ready it is read and the next one
 * started. *distMm / *status / *objects: nearest valid target (RangeStatus 0),
 * else the first target with its status; no target -> 0 mm, status 255.
 * Without new data the last values are returned. Returns 1 for new data. */
uint8_T MC_ToF_Read(real32_T *distMm, uint8_T *status, uint8_T *objects);

void MC_ToF_Release(void);

#else
#define MC_ToF_Setup(a, t, c) (0)
#define MC_ToF_Read(d, s, o) (0U)
#define MC_ToF_Release() ((void)0)
#endif

#ifdef __cplusplus
}
#endif

#define MC_TOF_NO_TARGET 255U

#endif /* MC_TOF_H */
