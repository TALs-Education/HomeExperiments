/* High-resolution, low-frequency PWM for the Temperature Control board on the
 * Arduino Uno R4 Minima (Renesas RA4M1).
 *
 * Adapted from MW_R4PWM (HexaMotor V03 blocks). Frequency 500 Hz - 50 kHz,
 * chosen by the user. The heater MOSFETs (AO3400A) are switched straight from
 * the MCU pin through 1 kOhm, so each edge takes 0.3-0.6 us (measured). Over
 * this range the switching loss stays below about 2 % of the heater power,
 * but every pulse is about 1.6 us longer than commanded: +0.2 % duty at
 * 1 kHz, +1.6 % at 10 kHz, about +8 % at 50 kHz (measured at a 50 % command:
 * 50.2 / 51.6 % at 1 / 10 kHz; 65.8 % at 100 kHz, outside the block range).
 *     counts per period = 48 MHz / (prescaler * frequency)
 *     1 kHz: 48000 counts (15.6 bits)    50 kHz: 960 counts (9.9 bits)
 * The 16-bit GPT channels (D9 = GPT7, D10 = GPT3) need a prescaler below
 * about 732 Hz; the core chooses it (500 Hz: /4, 24000 counts). The period
 * is read back from the timer, so the duty scaling is right at any frequency.
 * analogWrite() instead uses 8 bits at 490 Hz.
 *
 * The frequency is fixed at setup (no run-time change, unlike MW_R4PWM).
 * AGT pins are refused: the core uses an AGT for millis()/micros(). Each GPT
 * channel drives two pins from one counter, so a second pin on the same
 * channel is refused.
 */
#include "MW_TCPWM.h"

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
#include "Arduino.h"
#include "pwm.h"

#if !defined(ARDUINO_ARCH_RENESAS_UNO) && !defined(ARDUINO_ARCH_RENESAS)
#error "MW_TCPWM supports only Arduino Uno R4 / Nano R4 (Renesas) boards."
#endif

typedef struct {
    PwmOut  *pwm;
    uint8_T  pin;
    uint8_T  channel;   /* GPT channel */
    uint32_T period;    /* counts per period */
} tcPwm;

static tcPwm tcPwmInst[MW_TCPWM_MAX_INSTANCES];
static uint8_T tcPwmCount = 0;

static void tcPwmPinLow(uint8_T pin);

extern "C" int MW_TCPWM_Setup(uint8_T pin, real32_T freqHz, uint8_T *index)
{
    *index = 255;
    if (tcPwmCount >= MW_TCPWM_MAX_INSTANCES || pin >= PINS_COUNT) {
        return -1;
    }
    if (!(freqHz >= MW_TCPWM_MIN_FREQ_HZ) || freqHz > MW_TCPWM_MAX_FREQ_HZ) {
        return -1;
    }

    auto cfg = getPinCfgs(pin, PIN_CFG_REQ_PWM);
    if (cfg[0] == 0 || IS_PIN_AGT_PWM(cfg[0])) {
        return -1;
    }
    uint8_T channel = (uint8_T)GET_CHANNEL(cfg[0]);
    for (uint8_T i = 0; i < tcPwmCount; i++) {
        if (tcPwmInst[i].channel == channel) {
            return -1;
        }
    }

    tcPwmPinLow(pin);   /* off until the timer takes the pin */
    PwmOut *pwm = new PwmOut(pin);
    if (pwm == nullptr || !pwm->begin(freqHz, 0.0f)) {
        delete pwm;
        return -1;
    }

    tcPwm *p = &tcPwmInst[tcPwmCount];
    p->pwm = pwm;
    p->pin = pin;
    p->channel = channel;
    p->period = pwm->get_timer()->get_period_raw();
    pwm->pulseWidth_raw(0);
    *index = tcPwmCount++;
    return 0;
}

extern "C" void MW_TCPWM_SetDuty(uint8_T index, real32_T duty)
{
    if (index >= tcPwmCount) {
        return;
    }
    tcPwm *p = &tcPwmInst[index];
    if (!(duty > 0.0f)) {          /* also catches NaN */
        duty = 0.0f;
    } else if (duty > 1.0f) {
        duty = 1.0f;
    }
    p->pwm->pulseWidth_raw((int)(duty * (real32_T)p->period + 0.5f));
}

extern "C" uint32_T MW_TCPWM_PeriodCounts(uint8_T index)
{
    return (index < tcPwmCount) ? tcPwmInst[index].period : 0U;
}

/* Drives a pin as a plain output, LOW. end() hands the pin back as a floating
 * input: the fan's PWM input is pulled up inside the fan, so a floating pin
 * runs the fan at full speed, and a floating MOSFET gate can leave a heater
 * partly on. Every stop and start therefore leaves the pins driven LOW. */
static void tcPwmPinLow(uint8_T pin)
{
    pinMode(pin, OUTPUT);
    digitalWrite(pin, LOW);
}

extern "C" void MW_TCPWM_Release(void)
{
    for (uint8_T i = 0; i < tcPwmCount; i++) {
        tcPwmInst[i].pwm->pulseWidth_raw(0);
        tcPwmInst[i].pwm->end();
        delete tcPwmInst[i].pwm;
        tcPwmInst[i].pwm = nullptr;
        tcPwmPinLow(tcPwmInst[i].pin);
    }
    tcPwmCount = 0;
}

#endif
