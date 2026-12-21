/* MotorControl VL53L4CX time-of-flight sensor driver for Arduino Uno R4 Minima.
 *
 * Uses the STMicroelectronics "STM32duino VL53L4CX" library (thirdparty/vl53l4cx,
 * BSD-3-Clause) and the Arduino Wire library of the Renesas core.
 *
 * Timing (measured on the R4 Minima, 400 kHz I2C): checking data-ready takes
 * 0.2 ms; reading a measurement (histogram processing on the R4) about 3.8 ms,
 * clearing + restarting 1.5 ms. Run the block in its own, slower task
 * (multitasking model, e.g. 0.034 s) so the 2 ms control task can preempt it.
 *
 * MotorControl_PCB_V01: XSHUT pulled up (not an Arduino pin) -> xshut = -1, and
 * the I2C address is kept at the default (see MC_ToF.h).
 */
#include "MC_ToF.h"

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
#include "Arduino.h"
#include <Wire.h>
#include "vl53l4cx_class.h"

static VL53L4CX *mcTof = nullptr;
static uint8_T  mcTofOk = 0;
static real32_T mcTofDist = 0.0f;
static uint8_T  mcTofStatus = MC_TOF_NO_TARGET;
static uint8_T  mcTofObjects = 0;

extern "C" int MC_ToF_Setup(uint8_T addr8, uint32_T timingBudgetUs, uint32_T i2cClockHz)
{
    mcTofOk = 0;
    Wire.begin();
    Wire.setClock(i2cClockHz);
    if (mcTof == nullptr) {
        mcTof = new VL53L4CX(&Wire, -1);
    }
    if (mcTof == nullptr) {
        return -1;
    }
    mcTof->begin();
    int st = mcTof->InitSensor(addr8);
    if (st != 0) {
        return st;
    }
    st = mcTof->VL53L4CX_SetMeasurementTimingBudgetMicroSeconds(timingBudgetUs);
    if (st != 0) {
        return st;
    }
    st = mcTof->VL53L4CX_StartMeasurement();
    if (st != 0) {
        return st;
    }
    mcTofOk = 1;
    return 0;
}

extern "C" uint8_T MC_ToF_Read(real32_T *distMm, uint8_T *status, uint8_T *objects)
{
    uint8_T isNew = 0;
    if (mcTofOk) {
        uint8_t ready = 0;
        if (mcTof->VL53L4CX_GetMeasurementDataReady(&ready) == 0 && ready) {
            VL53L4CX_MultiRangingData_t d;
            if (mcTof->VL53L4CX_GetMultiRangingData(&d) == 0) {
                int n = d.NumberOfObjectsFound;
                int best = -1;
                for (int j = 0; j < n; j++) {
                    if (d.RangeData[j].RangeStatus == 0 &&
                        (best < 0 || d.RangeData[j].RangeMilliMeter < d.RangeData[best].RangeMilliMeter)) {
                        best = j;
                    }
                }
                if (best < 0 && n > 0) {
                    best = 0;                       /* no valid target: report the first one */
                }
                if (best >= 0) {
                    mcTofDist = (real32_T)d.RangeData[best].RangeMilliMeter;
                    mcTofStatus = (uint8_T)d.RangeData[best].RangeStatus;
                } else {
                    mcTofDist = 0.0f;
                    mcTofStatus = MC_TOF_NO_TARGET;
                }
                mcTofObjects = (uint8_T)n;
                isNew = 1;
            }
            mcTof->VL53L4CX_ClearInterruptAndStartMeasurement();
        }
    }
    *distMm = mcTofDist;
    *status = mcTofStatus;
    *objects = mcTofObjects;
    return isNew;
}

extern "C" void MC_ToF_Release(void)
{
    if (mcTof != nullptr && mcTofOk) {
        mcTof->VL53L4CX_StopMeasurement();
    }
    mcTofOk = 0;
}

#endif
