/* Averaged analog input with selectable reference for the Temperature Control
 * board on the Arduino Uno R4 Minima (Renesas RA4M1).
 * Adapted from MW_R4AnalogIn of the HexaMotor V03 blocks. */
#ifndef MW_TCANALOGIN_H
#define MW_TCANALOGIN_H

#include "rtwtypes.h"

#ifdef __cplusplus
extern "C" {
#endif

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )

/* ref: 0 = default (AVCC, 5 V), 1 = external (AREF pin, 3.3 V on the
 *      Temperature Control board), 2 = internal IVREF (1.43 V nominal).
 * The ADC reference is one setting for the whole board: the first block sets
 * it, and a block asking for a different reference returns -1 (the reference
 * stays as the first block set it). Returns 0 on success. */
int MW_TCAnalogIn_Setup(uint8_T pin, uint8_T ref);

/* Mean of nAvg conversions (1..64) at the requested resolution
 * (10, 12 or 14 bits), in counts. */
real32_T MW_TCAnalogIn_Read(uint8_T pin, uint8_T bits, uint8_T nAvg);

#else
#define MW_TCAnalogIn_Setup(p, r) (0)
#define MW_TCAnalogIn_Read(p, b, n) (0.0f)
#endif

#ifdef __cplusplus
}
#endif

#endif /* MW_TCANALOGIN_H */
