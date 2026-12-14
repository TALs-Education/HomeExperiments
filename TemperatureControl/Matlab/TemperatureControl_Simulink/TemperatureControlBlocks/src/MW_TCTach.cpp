/* Fan tachometer for the Temperature Control board on the Arduino Uno R4
 * Minima (Renesas RA4M1).
 *
 * Each tach pulse triggers an interrupt that counts it and stores its time
 * with micros(). Once per window the speed is
 *     rate = (pulses in the window) / (time of last pulse - time of the last
 *            pulse before the window)            [pulses/s]
 * so it is timed edge to edge and has no +-1 pulse counting error. With no
 * pulse in a whole window the rate is 0. A PC fan gives 2 pulses per
 * revolution: rpm = rate / 2 * 60 (done in the block).
 *
 * Pulses closer than 100 us apart (> 300 000 rpm for 2 pulses/rev) are
 * ignored as noise.
 */
#include "MW_TCTach.h"

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
#include "Arduino.h"

#if !defined(ARDUINO_ARCH_RENESAS_UNO) && !defined(ARDUINO_ARCH_RENESAS)
#error "MW_TCTach supports only Arduino Uno R4 / Nano R4 (Renesas) boards."
#endif

#define TCTACH_MIN_GAP_US 100UL

typedef struct {
    uint8_T           pin;
    volatile uint32_T count;   /* pulses since setup */
    volatile uint32_T tLast;   /* micros() of the last pulse */
    uint32_T          c0;      /* count at the start of the window */
    uint32_T          t0;      /* time of the last pulse before the window */
    uint32_T          wStart;  /* micros() when the window started */
    real32_T          rate;    /* last result, pulses/s */
} tcTach;

static tcTach tcTachInst[MW_TCTACH_MAX_INSTANCES];
static uint8_T tcTachN = 0;

static inline void tcTachEdge(tcTach *p)
{
    uint32_T now = micros();
    if (p->count != 0U && (now - p->tLast) < TCTACH_MIN_GAP_US) {
        return;
    }
    p->tLast = now;
    p->count++;
}

static void tcTachIsr0(void) { tcTachEdge(&tcTachInst[0]); }
static void tcTachIsr1(void) { tcTachEdge(&tcTachInst[1]); }

extern "C" int MW_TCTach_Setup(uint8_T pin, uint8_T pullup, uint8_T edge, uint8_T *index)
{
    *index = 255;
    if (tcTachN >= MW_TCTACH_MAX_INSTANCES || pin >= PINS_COUNT) {
        return -1;
    }
    for (uint8_T i = 0; i < tcTachN; i++) {
        if (tcTachInst[i].pin == pin) {
            return -1;
        }
    }
    int irq = digitalPinToInterrupt(pin);
    if (irq < 0) {
        return -1;
    }
    tcTach *p = &tcTachInst[tcTachN];
    p->pin = pin;
    p->count = 0;
    p->tLast = 0;
    p->c0 = 0;
    p->t0 = 0;
    p->wStart = micros();
    p->rate = 0.0f;

    pinMode(pin, pullup ? INPUT_PULLUP : INPUT);
    attachInterrupt(irq, (tcTachN == 0) ? tcTachIsr0 : tcTachIsr1,
                    edge ? RISING : FALLING);
    *index = tcTachN++;
    return 0;
}

extern "C" real32_T MW_TCTach_PulseRate(uint8_T index, real32_T windowSec)
{
    if (index >= tcTachN) {
        return 0.0f;
    }
    tcTach *p = &tcTachInst[index];
    uint32_T now = micros();
    uint32_T winUs = (windowSec > 0.001f) ? (uint32_T)(windowSec * 1.0e6f) : 1000UL;
    if ((now - p->wStart) < winUs) {
        return p->rate;                /* hold the last result */
    }

    noInterrupts();
    uint32_T c = p->count;
    uint32_T t = p->tLast;
    interrupts();

    uint32_T n = c - p->c0;
    if (n == 0U) {
        p->rate = 0.0f;                /* no pulse in a whole window */
    } else if (p->c0 == 0U) {
        /* first pulses after setup: no reference pulse yet, count only */
        p->rate = (real32_T)n * 1.0e6f / (real32_T)(now - p->wStart);
    } else {
        uint32_T dt = t - p->t0;
        p->rate = (dt > 0U) ? (real32_T)n * 1.0e6f / (real32_T)dt : 0.0f;
    }
    p->c0 = c;
    p->t0 = t;
    p->wStart = now;
    return p->rate;
}

extern "C" uint32_T MW_TCTach_Count(uint8_T index)
{
    return (index < tcTachN) ? tcTachInst[index].count : 0U;
}

extern "C" void MW_TCTach_Release(void)
{
    for (uint8_T i = 0; i < tcTachN; i++) {
        detachInterrupt(digitalPinToInterrupt(tcTachInst[i].pin));
    }
    tcTachN = 0;
}

#endif
