/* MotorControl DRV8838 motor driver for Arduino Uno R4 Minima.
 *
 * EN  = PWM from a GPT timer (MC_PWM driver, high resolution, e.g. 20 kHz)
 * PH  = digital output, direction
 * The DRV8838 brakes (both outputs low) while EN is low. Its EN and PH
 * inputs have internal pull-downs, so the motor is off while the board
 * resets or is being programmed.
 *
 * The motor stops:
 *  - when the model terminates (stop time reached or Stop pressed):
 *    Release -> duty 0, PHASE low;
 *  - optionally, when the PC disconnects (stopOnDisconnect): the USB serial
 *    DTR line drops when the host closes the port (Simulink Disconnect,
 *    MATLAB closed, cable to the PC unplugged while the board has power).
 *    External mode can't work without DTR (the R4 core sends nothing over
 *    USB serial while DTR is low), so it is asserted while Simulink is
 *    connected. The stop latches until the model restarts.
 */
#include "MC_MotorDriver.h"
#include "MC_PWM.h"

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
#include "Arduino.h"
#include "tusb.h"

typedef struct {
    uint8_T pwmIndex;
    uint8_T phasePin;
    uint8_T phase;            /* last PHASE level written */
    uint8_T stopOnDisconnect;
    uint8_T hostSeen;         /* DTR was high at least once */
    uint8_T latchedStop;      /* stopped because the host disconnected */
} mcMotor_t;

static mcMotor_t mcMotor[MC_MOTOR_MAX_INSTANCES];
static uint8_T mcMotorCount = 0;

extern "C" int MC_Motor_Setup(uint8_T pwmPin, uint8_T phasePin, real32_T freqHz,
                              uint8_T stopOnDisconnect, uint8_T *index)
{
    *index = 255;
    if (mcMotorCount >= MC_MOTOR_MAX_INSTANCES || phasePin >= PINS_COUNT || phasePin == pwmPin) {
        return -1;
    }
    pinMode(phasePin, OUTPUT);
    digitalWrite(phasePin, LOW);
    uint8_T pwmIndex = 255;
    if (MC_PWM_Setup(pwmPin, freqHz, freqHz, &pwmIndex) != 0) {
        return -1;
    }
    MC_PWM_SetDuty(pwmIndex, 0.0f);
    mcMotor_t *m = &mcMotor[mcMotorCount];
    m->pwmIndex = pwmIndex;
    m->phasePin = phasePin;
    m->phase = 0;
    m->stopOnDisconnect = stopOnDisconnect;
    m->hostSeen = 0;
    m->latchedStop = 0;
    *index = mcMotorCount++;
    return 0;
}

extern "C" uint8_T MC_Motor_Set(uint8_T index, real32_T duty, uint8_T phaseHigh)
{
    if (index >= mcMotorCount) {
        return 0;
    }
    mcMotor_t *m = &mcMotor[index];
    if (m->stopOnDisconnect && !m->latchedStop) {
        if (tud_cdc_connected()) {
            m->hostSeen = 1;
        } else {
            /* host gone (or never there): stop and stay stopped */
            m->latchedStop = 1;
        }
    }
    if (m->latchedStop) {
        MC_PWM_SetDuty(m->pwmIndex, 0.0f);
        if (m->phase) {
            digitalWrite(m->phasePin, LOW);
            m->phase = 0;
        }
        return 0;
    }
    uint8_T ph = phaseHigh ? 1 : 0;
    if (ph != m->phase) {
        digitalWrite(m->phasePin, ph ? HIGH : LOW);
        m->phase = ph;
    }
    MC_PWM_SetDuty(m->pwmIndex, duty);   /* clamps to 0..1, NaN -> 0 */
    return 1;
}

extern "C" void MC_Motor_Release(void)
{
    for (uint8_T i = 0; i < mcMotorCount; i++) {
        MC_PWM_SetDuty(mcMotor[i].pwmIndex, 0.0f);
        digitalWrite(mcMotor[i].phasePin, LOW);
    }
    MC_PWM_Release();
    mcMotorCount = 0;
}

#endif
