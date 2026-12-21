/* MotorControl encoder (Uno R4 Minima): count + velocity from pulse timing.
 *
 * Adapted from MW_EncoderVelocity.cpp of the HexaMotor V03 blocks (same
 * algorithm). Changes: MC_ names and a direction sign
 * so that with the MotorControl shield a positive motor voltage (DRV8838
 * PHASE low) counts up; the reverse flag inverts it.
 *
 * Every counted edge is timestamped with micros() (default) or, with timeBase = 1, with the
 * 48 MHz cycle counter (DWT->CYCCNT: no ms-rollover race, 1/48 us resolution); highPriority
 * raises the edge interrupts above USB so the stamps are not delayed. The interval to the
 * previous edge goes into a ring buffer, and the velocity is the inverse of
 * the moving average of the last N intervals:
 *
 *     edges/s = dir * 1e6 * n / sum(dt_i)
 *
 * The average restarts (buffer cleared) when the direction changes or when
 * an interval exceeds the stall timeout, so turnaround and stall intervals
 * never pollute the average. A reversal is accepted only after two
 * consecutive reversed edges; a single opposite edge is treated as a glitch
 * and the interval around it is skipped.
 *
 * Reversal plausibility: the motor has to slow down before it can reverse,
 * so a reversal is only possible when the edge intervals are long. While the
 * last interval and the time since the last edge are both shorter than
 * MC_ENC_REV_MIN_US, reversed edges are misreads (noise, or A/B read after
 * the other channel already changed): they are counted in the confirmed
 * direction and the interval around them is skipped, so a pair of misreads
 * cannot flip the direction (which showed up as a short negative dip).
 * The decay and stall checks also restart at such a misread edge (it shows
 * the motor is moving); at low speed they behave exactly as before.
 *
 * Time-bounded window (maxWindowUs > 0): instead of always averaging the
 * last N intervals, the newest intervals are used while their span stays
 * within maxWindowUs, but at least one full cycle of edgeMode intervals, and
 * the count is rounded down to whole cycles (4 in 4x mode) so the A/B phase
 * error cancels. Long average at high speed, short (low lag) at low speed.
 * maxWindowUs = 0 keeps the fixed window of N intervals.
 *
 * Decay tolerance: with decay on, the rate is bounded only when the time
 * since the last edge exceeds decayTol x the average interval, and then by
 * elapsed / decayTol (continuous). decayTol > 1 keeps uneven edge spacing
 * from triggering the bound while running; decayTol = 1 is the original
 * behaviour.
 *
 * Count anchor (anchorTau > 0): edge timing reports the speed of the motion
 * between edges, so with uneven (stick-slip) motion at low speed its time
 * average is biased. The output is corrected so that its integral follows
 * the edge count:  out = rate + err / anchorTau,  err = count - integral(out),
 * kept as a small running error so float precision holds for any run length.
 * Fast response of edge timing, zero long-term bias of counting.
 *
 * Output filter (filtTau > 0): first-order low-pass on the output,
 * y += (out - y) * dt / (filtTau + dt), with dt measured between reads. Reset to 0
 * on stall. A few ms smooths the edge-timing ripple with little lag.
 */
#include "MC_MotorEncoder.h"

#if !( defined(MATLAB_MEX_FILE) || defined(RSIM_PARAMETER_LOADING) || defined(RSIM_WITH_SL_SOLVER) )
#include "Arduino.h"

/* Shortest edge interval at which a direction reversal is possible [us]
 * (2 ms = 500 edges/s, about 8.8 rad/s at the output shaft of the Pololu
 * 29.86:1 micro gearmotor with the 12 CPR encoder in 4x) */
#ifndef MC_ENC_REV_MIN_US
#define MC_ENC_REV_MIN_US 2000U
#endif

typedef struct {
    volatile uint32_T buf[MC_ENC_MAX_WINDOW];
    volatile uint32_T sum;          /* sum of the n intervals in buf [us] */
    volatile uint8_T  n;            /* number of valid intervals */
    volatile uint8_T  head;         /* next write position */
    volatile uint32_T lastEdgeUs;   /* last edge used for timing */
    volatile uint32_T lastAnyUs;    /* last edge of any kind (decay, stall) */
    volatile uint32_T lastDtUs;     /* last interval pushed to the average */
    volatile uint8_T  hasLast;
    volatile int8_T   dir;          /* confirmed direction, +1 / -1 */
    volatile uint8_T  revPending;   /* 1 = last edge was opposite to dir */
    volatile int32_T  count;
    uint8_T  window;
    uint32_T timeoutUs;
    uint8_T  decay;
    real32_T decayTol;      /* decay starts at elapsed > decayTol * average interval */
    uint32_T maxWindowUs;   /* 0 = fixed window of N intervals */
    real32_T anchorTau;     /* count anchor time constant [s], 0 = off */
    real32_T anchorErr;     /* count - integral of the output [edges] (stays small) */
    real32_T filtTau;       /* output low-pass time constant [s], 0 = off */
    real32_T filtOut;       /* output low-pass state [edges/s] */
    int32_T  lastCount;
    uint32_T lastReadUs;
    uint8_T  readInit;
    uint8_T  pinA;
    uint8_T  pinB;
    uint8_T  edgeMode;
    int8_T   sign;          /* +1 / -1: direction convention (see MC_Enc_Setup) */
    uint8_T  useCycles;     /* time stamps: 0 = micros() [us], 1 = DWT cycle counter [1/48 us] */
    real32_T tps;           /* time-stamp ticks per second (1e6 or 48e6) */
    uint32_T revMin;        /* MC_ENC_REV_MIN_US in ticks */
} mcEnc_t;

static mcEnc_t mcEnc[MC_ENC_MAX_INSTANCES];

/* Time stamp in the instance's ticks (micros() or the 48 MHz cycle counter). All intervals,
 * timeouts and limits of an instance are kept in these ticks (names still say Us). */
static inline uint32_T mcNow(const mcEnc_t *e)
{
    return e->useCycles ? DWT->CYCCNT : micros();
}
static uint8_T mcEncCount = 0;

static inline void mcEncResetAverage(mcEnc_t *e)
{
    e->n = 0;
    e->head = 0;
    e->sum = 0;
}

static void mcEncEdge(mcEnc_t *e, int8_T dir)
{
    uint32_T now = mcNow(e);
    dir = (int8_T)(dir * e->sign);
    if (!e->hasLast) {
        e->count += dir;
        e->dir = dir;
        e->revPending = 0;
        e->lastEdgeUs = now;
        e->lastAnyUs = now;
        e->lastDtUs = 0xFFFFFFFFU;
        e->hasLast = 1;
        return;
    }
    if (dir != e->dir) {
        uint8_T plausible = (e->n == 0) || (e->lastDtUs >= e->revMin) ||
                            ((now - e->lastEdgeUs) >= e->revMin);
        if (!plausible) {
            /* Too fast to reverse: a misread edge. Count it in the confirmed
             * direction, skip the interval around it, and keep the decay
             * clock running from it (the motor is moving). */
            e->count += e->dir;
            e->revPending = 1;
            e->lastAnyUs = now;
            return;
        }
        e->count += dir;
        if (!e->revPending) {
            /* Possible glitch: wait for a second reversed edge before
             * accepting the reversal; keep the average and last edge time */
            e->revPending = 1;
            return;
        }
        /* Two reversed edges in a row: real reversal, restart the average */
        e->revPending = 0;
        e->dir = dir;
        mcEncResetAverage(e);
        e->lastEdgeUs = now;
        e->lastAnyUs = now;
        e->lastDtUs = 0xFFFFFFFFU;       /* new direction: no interval yet */
        return;
    }
    e->count += dir;
    if (e->revPending) {
        /* The single reversed edge was a glitch. Skip this interval
         * (it is split or stretched by the glitch) and resume. */
        e->revPending = 0;
        e->lastEdgeUs = now;
        e->lastAnyUs = now;
        return;
    }
    uint32_T dt = now - e->lastEdgeUs;   /* wrap-safe */
    e->lastDtUs = dt;
    if (dt > e->timeoutUs) {
        mcEncResetAverage(e);           /* stall: restart the average */
    } else {
        if (e->n >= e->window) {
            e->sum -= e->buf[e->head];   /* drop oldest */
        } else {
            e->n++;
        }
        e->buf[e->head] = dt;
        e->sum += dt;
        e->head = (uint8_T)((e->head + 1) % e->window);
    }
    e->lastEdgeUs = now;
    e->lastAnyUs = now;
}

/* Same quadrature convention as MW_ArduinoEncoder.cpp */
static inline void mcEncProcessA(mcEnc_t *e)
{
    int a = digitalRead(e->pinA);
    int b = digitalRead(e->pinB);
    int8_T dir = (a == HIGH) ? ((b == LOW) ? 1 : -1) : ((b == HIGH) ? 1 : -1);
    mcEncEdge(e, dir);
}

static inline void mcEncProcessB(mcEnc_t *e)
{
    int a = digitalRead(e->pinA);
    int b = digitalRead(e->pinB);
    int8_T dir = (b == HIGH) ? ((a == HIGH) ? 1 : -1) : ((a == LOW) ? 1 : -1);
    mcEncEdge(e, dir);
}

static inline void mcEncProcessARising(mcEnc_t *e)
{
    /* A just rose: B low -> forward */
    mcEncEdge(e, (digitalRead(e->pinB) == LOW) ? 1 : -1);
}

static void mcEncIsrA(mcEnc_t *e)
{
    if (e->edgeMode == 1) {
        mcEncProcessARising(e);
    } else {
        mcEncProcessA(e);
    }
}

static void MCEnc_ISR0_A() { mcEncIsrA(&mcEnc[0]); }
static void MCEnc_ISR0_B() { mcEncProcessB(&mcEnc[0]); }
static void MCEnc_ISR1_A() { mcEncIsrA(&mcEnc[1]); }
static void MCEnc_ISR1_B() { mcEncProcessB(&mcEnc[1]); }
static void MCEnc_ISR2_A() { mcEncIsrA(&mcEnc[2]); }
static void MCEnc_ISR2_B() { mcEncProcessB(&mcEnc[2]); }
static void MCEnc_ISR3_A() { mcEncIsrA(&mcEnc[3]); }
static void MCEnc_ISR3_B() { mcEncProcessB(&mcEnc[3]); }

typedef void (*mcEncIsr_t)();
static const mcEncIsr_t mcEncIsrA_tbl[MC_ENC_MAX_INSTANCES] = {MCEnc_ISR0_A, MCEnc_ISR1_A, MCEnc_ISR2_A, MCEnc_ISR3_A};
static const mcEncIsr_t mcEncIsrB_tbl[MC_ENC_MAX_INSTANCES] = {MCEnc_ISR0_B, MCEnc_ISR1_B, MCEnc_ISR2_B, MCEnc_ISR3_B};

#if defined(ARDUINO_ARCH_RENESAS_UNO)
static int mcEncIrqChannel(uint8_T pin)
{
    if (pin >= PINS_COUNT) return -1;
    auto cfg = getPinCfgs(pin, PIN_CFG_REQ_INTERRUPT);
    if (cfg[0] == 0) return -1;
    return GET_CHANNEL(cfg[0]);
}
#endif

extern "C" int MC_Enc_Setup(uint8_T pinA, uint8_T pinB, uint8_T edgeMode, uint8_T window,
                               uint32_T timeoutUs, uint8_T decay, real32_T decayTol,
                               uint32_T maxWindowUs, real32_T anchorTau, real32_T filtTau,
                               uint8_T reverse, uint8_T timeBase, uint8_T highPriority,
                               uint8_T *index)
{
    if (mcEncCount >= MC_ENC_MAX_INSTANCES) return -1;
    if (window < 1) window = 1;
    if (window > MC_ENC_MAX_WINDOW) window = MC_ENC_MAX_WINDOW;
    if ((edgeMode != 1) && (edgeMode != 2) && (edgeMode != 4)) edgeMode = 4;
    if (decayTol < 1.0f) decayTol = 1.0f;

#if defined(ARDUINO_ARCH_RENESAS_UNO)
    /* Pins that get an interrupt need an IRQ; A and B need different IRQs */
    int chA = mcEncIrqChannel(pinA);
    if (chA < 0) return -1;
    if (edgeMode == 4) {
        int chB = mcEncIrqChannel(pinB);
        if ((chB < 0) || (chA == chB)) return -1;
    }
#endif

    mcEnc_t *e = &mcEnc[mcEncCount];
    e->sum = 0;
    e->n = 0;
    e->head = 0;
    e->hasLast = 0;
    e->lastAnyUs = 0;
    e->lastDtUs = 0xFFFFFFFFU;
    e->dir = 1;
    e->revPending = 0;
    e->count = 0;
    e->window = window;
    e->timeoutUs = timeoutUs;
    e->decay = decay;
    e->decayTol = decayTol;
    e->maxWindowUs = maxWindowUs;
    e->anchorTau = (anchorTau > 0.0f) ? anchorTau : 0.0f;
    e->anchorErr = 0.0f;
    e->filtTau = (filtTau > 0.0f) ? filtTau : 0.0f;
    e->filtOut = 0.0f;
    e->lastCount = 0;
    e->lastReadUs = 0;
    e->readInit = 0;
    e->pinA = pinA;
    e->pinB = pinB;
    e->edgeMode = edgeMode;
    /* The quadrature decoding below (from the HexaMotor driver) counts down
     * when the MotorControl shield drives the motor with a positive voltage
     * (DRV8838 PHASE low), so the default sign is -1. */
    e->sign = reverse ? (int8_T)1 : (int8_T)-1;
    /* time base: the 48 MHz cycle counter has no ms-rollover race and 1/48 us resolution */
    e->useCycles = timeBase ? 1 : 0;
    e->tps = e->useCycles ? 48.0e6f : 1.0e6f;
    if (e->useCycles) {
        CoreDebug->DEMCR |= CoreDebug_DEMCR_TRCENA_Msk;
        DWT->CTRL |= DWT_CTRL_CYCCNTENA_Msk;
        e->timeoutUs = timeoutUs * 48U;
        e->maxWindowUs = maxWindowUs * 48U;
    }
    e->revMin = e->useCycles ? MC_ENC_REV_MIN_US * 48U : MC_ENC_REV_MIN_US;

    pinMode(pinA, INPUT);
    pinMode(pinB, INPUT);
    attachInterrupt(digitalPinToInterrupt(pinA), mcEncIsrA_tbl[mcEncCount],
                    (edgeMode == 1) ? RISING : CHANGE);
    if (edgeMode == 4) {
        attachInterrupt(digitalPinToInterrupt(pinB), mcEncIsrB_tbl[mcEncCount], CHANGE);
    }
#if defined(ARDUINO_ARCH_RENESAS_UNO)
    if (highPriority) {
        /* edge interrupts above USB (12) and the model step: raise the pin-interrupt
         * slots (events ICU_IRQ0..15) from the core default 12 to 8 */
        for (int i = 0; i < 32; i++) {
            uint32_t ev = R_ICU->IELSR[i] & 0x1FF;
            if (ev >= ELC_EVENT_ICU_IRQ0 && ev <= ELC_EVENT_ICU_IRQ15) NVIC_SetPriority((IRQn_Type)i, 8);
        }
    }
#endif
    *index = mcEncCount++;
    return 0;
}

extern "C" real32_T MC_Enc_Read(uint8_T index, int32_T *count)
{
    if (index >= mcEncCount) {
        *count = 0;
        return 0.0f;
    }
    mcEnc_t *e = &mcEnc[index];

    noInterrupts();
    uint32_T sum = e->sum;
    uint8_T  n = e->n;
    uint32_T lastEdgeUs = e->lastAnyUs;   /* any edge: misreads still mean motion */
    uint8_T  hasLast = e->hasLast;
    int8_T   dir = e->dir;
    *count = e->count;
    if ((e->maxWindowUs > 0) && (n > 0)) {
        /* Time-bounded window: newest intervals first, at least one full
         * cycle, span <= maxWindowUs, whole cycles only (at most N = window
         * iterations, a few us at 48 MHz) */
        uint8_T  m = e->edgeMode;
        uint8_T  w = e->window;
        uint32_T span = 0, spanBest = 0;
        uint8_T  k = 0, kBest = 0;
        for (uint8_T i = 0; i < n; i++) {
            uint32_T dti = e->buf[(uint8_T)((e->head + w - 1 - i) % w)];
            if ((k >= m) && (span + dti > e->maxWindowUs)) break;
            span += dti;
            k++;
            if ((k % m) == 0) {
                kBest = k;
                spanBest = span;
            }
        }
        if (kBest == 0) {                       /* less than one cycle available */
            kBest = k;
            spanBest = span;
        }
        n = kBest;
        sum = spanBest;
    }
    interrupts();

    uint32_T now = mcNow(e);
    real32_T rate = 0.0f;
    uint8_T  stalled = !hasLast || ((now - lastEdgeUs) > e->timeoutUs);
    if (hasLast && (n > 0)) {
        uint32_T elapsed = now - lastEdgeUs;
        if (elapsed <= e->timeoutUs) {           /* else stalled: rate 0 */
            real32_T avgDt = (real32_T)sum / (real32_T)n;
            if (e->decay && ((real32_T)elapsed > e->decayTol * avgDt)) {
                avgDt = (real32_T)elapsed / e->decayTol; /* slowing down: bound the rate, continuous */
            }
            rate = (real32_T)dir * e->tps / avgDt;
        }
    }

    if ((e->anchorTau > 0.0f) || (e->filtTau > 0.0f)) {
        /* time and edges since the previous read */
        if (!e->readInit) {
            e->anchorErr = 0.0f;
            e->filtOut = 0.0f;
            e->lastCount = *count;
            e->lastReadUs = now;
            e->readInit = 1;
        }
        real32_T dt = (real32_T)(now - e->lastReadUs) / e->tps;
        e->lastReadUs = now;
        int32_T newEdges = *count - e->lastCount;
        e->lastCount = *count;
        if (stalled) {
            /* no edge for the stall timeout: the motor is stopped, speed is exactly 0 */
            e->anchorErr = 0.0f;
            e->filtOut = 0.0f;
            return 0.0f;
        }
        if (e->anchorTau > 0.0f) {
            /* count anchor: integral of the output follows the edge count */
            e->anchorErr += (real32_T)newEdges;
            rate += e->anchorErr / e->anchorTau;
            e->anchorErr -= dt * rate;                       /* what the output has integrated */
        }
        if (e->filtTau > 0.0f) {
            /* first-order output low-pass */
            e->filtOut += (rate - e->filtOut) * dt / (e->filtTau + dt);
            rate = e->filtOut;
        }
    }
    return rate;
}

/* Last edge for analysis (optional block output): its time since the first call [s] and the
 * edge count right after it, read together */
static uint32_T mcEncT0 = 0;
static uint8_T mcEncT0Set = 0;
extern "C" real32_T MC_Enc_LastEdge(uint8_T index, int32_T *countAtEdge)
{
    if (!mcEncT0Set) {
        mcEncT0 = mcNow(&mcEnc[index < mcEncCount ? index : 0]);
        mcEncT0Set = 1;
    }
    if (index >= mcEncCount || !mcEnc[index].hasLast) {
        *countAtEdge = 0;
        return 0.0f;
    }
    noInterrupts();
    uint32_T last = mcEnc[index].lastAnyUs;
    *countAtEdge = mcEnc[index].count;
    interrupts();
    return (real32_T)(int32_T)(last - mcEncT0) / mcEnc[index].tps;
}

extern "C" void MC_Enc_Release(void)
{
    for (uint8_T i = 0; i < mcEncCount; i++) {
        detachInterrupt(digitalPinToInterrupt(mcEnc[i].pinA));
        if (mcEnc[i].edgeMode == 4) {
            detachInterrupt(digitalPinToInterrupt(mcEnc[i].pinB));
        }
    }
    mcEncCount = 0;
}

#endif
