/* Averaged analog input with selectable reference for the Temperature Control
 * board on the Arduino Uno R4 Minima (Renesas RA4M1).
 *
 * Adapted from MW_R4AnalogIn (HexaMotor V03 blocks). Changes:
 *   - averages nAvg back-to-back conversions per step (the MCP9701A outputs
 *     are RC-filtered at 15.9 Hz, so the average removes ADC noise only);
 *   - returns the mean in counts as real32_T, so the averaging keeps its
 *     sub-count resolution.
 *
 * The reference is set once at setup with analogReference() (it closes and
 * reopens the ADC, so it isn't repeated every step). The model's setup code
 * runs after the support package's hardware init, so this setting wins over
 * the board's "Analog input reference voltage" option.
 *
 * analogReadResolution() is a global setting of the core, so it is set
 * before every read. The ADC always converts at 14 bits; the core scales.
 */
#include "MW_TCAnalogIn.h"

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
#include "Arduino.h"

#if !defined(ARDUINO_ARCH_RENESAS_UNO) && !defined(ARDUINO_ARCH_RENESAS)
#error "MW_TCAnalogIn supports only Arduino Uno R4 / Nano R4 (Renesas) boards."
#endif

static int8_T tcAinRef = -1;   /* reference already set, -1 = none */

static uint8_t tcAinMode(uint8_T ref)
{
    switch (ref) {
        case 1:  return AR_EXTERNAL;
        /* IVREF, 1.43 V nominal. The core's AR_INTERNAL_1_5V/2_0V/2_5V modes
         * read 0 on the Uno R4 Minima (tested in the HexaMotor project). */
        case 2:  return AR_INTERNAL;
        default: return AR_DEFAULT;
    }
}

extern "C" int MW_TCAnalogIn_Setup(uint8_T pin, uint8_T ref)
{
    if (pin >= PINS_COUNT) {
        return -1;
    }
    if (tcAinRef < 0) {
        analogReference(tcAinMode(ref));
        tcAinRef = (int8_T)ref;
    } else if (tcAinRef != (int8_T)ref) {
        return -1;
    }
    return 0;
}

extern "C" real32_T MW_TCAnalogIn_Read(uint8_T pin, uint8_T bits, uint8_T nAvg)
{
    if (nAvg < 1) {
        nAvg = 1;
    } else if (nAvg > 64) {
        nAvg = 64;
    }
    analogReadResolution(bits);
    uint32_T sum = 0;
    for (uint8_T i = 0; i < nAvg; i++) {
        sum += (uint32_T)analogRead(pin);
    }
    return (real32_T)sum / (real32_T)nAvg;
}

#endif
