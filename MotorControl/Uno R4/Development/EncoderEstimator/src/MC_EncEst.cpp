/* MotorControl Encoder Estimator (Uno R4 Minima).
 *
 * Event-driven speed and angle estimation for the gearmotor encoder, from the R8
 * high-rate experiment (FastLoop sketch):
 *  - every encoder edge is time-stamped in its interrupt with the 48 MHz cycle counter
 *    (DWT->CYCCNT); the pin interrupts are raised to priority 8 so the stamps are exact
 *    (USB is 12, the Simulink step runs in PendSV at the lowest priority);
 *  - the 12 edges of a motor turn are unevenly spaced (about +-0.05 counts): a 12-entry
 *    table of edge offsets is learned online from steady whole turns (or given);
 *  - observer: every step the angle and speed are predicted (with the motor model
 *    w' = (Kw (V - Vc sign w) - w) / tau if the applied voltage is wired in), and at
 *    every new edge corrected with the edge's exact angle and time stamp
 *    (alpha-beta: angle += alpha r, speed += beta r / dt_edge);
 *  - also: single-edge calibrated speed (T1) and one-turn edge timing (T12, as the
 *    Motor Encoder block) for comparison.
 * The step period is measured with the cycle counter, so any sample time works.
 * Angles are relative to the first step (integer counts first, for float precision).
 */
#include <Arduino.h>
#include "MC_EncEst.h"

#define EE_N 32                     /* edge ring (power of 2) */
static const float EE_FCPU = 48.0e6f;

static volatile int32_t eeCount = 0;
static volatile uint32_t eeN = 0;
static volatile uint32_t eeT[EE_N];
static volatile int32_t eeB[EE_N];
static int8_t eeSign = -1;
static uint8_t eePinA = 2, eePinB = 3;

static uint8_t eeReady = 0, eeStarted = 0;
static float eeRpc, eeAl, eeBe, eeKw, eeTau, eeVc, eeCalRate, eeStall;
static uint8_t eeModel, eeLearn;
static float eeDev[12];
static int32_t eeC0 = 0;
static uint32_t eeSeen = 0, eePrevStep = 0, eeTurnP = 0, eeT0 = 0;
static float eeTh = 0, eeW = 0;

static inline int eeMod12(int32_t b) { int m = (int)(b % 12); return m < 0 ? m + 12 : m; }
static inline float eeRel(int32_t b) { return (float)(b - eeC0) + eeDev[eeMod12(b)]; }
static inline float eeSgn(float x) { return (x > 0) ? 1.0f : ((x < 0) ? -1.0f : 0.0f); }

static inline void eeEdge(int8_t d)
{
    uint32_t t = DWT->CYCCNT;
    d = (int8_t)(d * eeSign);
    int32_t c = eeCount + d;
    eeCount = c;
    uint32_t k = eeN & (EE_N - 1);
    eeT[k] = t;
    eeB[k] = (d > 0) ? c : c + 1;       /* boundary crossed: same label in both directions */
    eeN = eeN + 1;
}
/* Same quadrature convention as MC_MotorEncoder.cpp / MW_ArduinoEncoder.cpp */
static void eeIsrA(void)
{
    int a = digitalRead(eePinA), b = digitalRead(eePinB);
    eeEdge((a == HIGH) ? ((b == LOW) ? 1 : -1) : ((b == HIGH) ? 1 : -1));
}
static void eeIsrB(void)
{
    int a = digitalRead(eePinA), b = digitalRead(eePinB);
    eeEdge((b == HIGH) ? ((a == HIGH) ? 1 : -1) : ((a == LOW) ? 1 : -1));
}

extern "C" int MC_EncEst_Setup(uint8_T pinA, uint8_T pinB, uint8_T reverse, real32_T radPerCount,
                               real32_T alpha, real32_T beta, uint8_T useModel, real32_T kw,
                               real32_T tau, real32_T vc, uint8_T learnCal, real32_T calRate,
                               const real32_T *calTable, real32_T stallTime)
{
    eePinA = pinA; eePinB = pinB;
    eeSign = reverse ? (int8_t)1 : (int8_t)-1;   /* default: V > 0 counts up (as Motor Encoder) */
    eeRpc = radPerCount; eeAl = alpha; eeBe = beta;
    eeModel = useModel; eeKw = kw; eeTau = (tau > 1e-4f) ? tau : 1e-4f; eeVc = vc;
    eeLearn = learnCal; eeCalRate = calRate; eeStall = stallTime;
    for (int i = 0; i < 12; i++) eeDev[i] = calTable[i];
    CoreDebug->DEMCR |= CoreDebug_DEMCR_TRCENA_Msk;
    DWT->CTRL |= DWT_CTRL_CYCCNTENA_Msk;
    pinMode(pinA, INPUT);
    pinMode(pinB, INPUT);
    attachInterrupt(digitalPinToInterrupt(pinA), eeIsrA, CHANGE);
    attachInterrupt(digitalPinToInterrupt(pinB), eeIsrB, CHANGE);
    /* raise the pin interrupts (events ICU_IRQ0..15) from the core default 12 to 8 */
    for (int i = 0; i < 32; i++) {
        uint32_t ev = R_ICU->IELSR[i] & 0x1FF;
        if (ev >= ELC_EVENT_ICU_IRQ0 && ev <= ELC_EVENT_ICU_IRQ15) NVIC_SetPriority((IRQn_Type)i, 8);
    }
    eeReady = 1;
    eeStarted = 0;
    return 0;
}

/* Learn the edge offsets from one whole turn that ends at edge index k (boundary multiple of 12) */
static void eeLearnTurn(const uint32_t *et, const int32_t *eb, uint32_t k)
{
    int32_t bEnd = eb[k & (EE_N - 1)];
    if (eeMod12(bEnd) != 0) return;
    int dir;
    if (eb[(k - 1) & (EE_N - 1)] == bEnd - 1) dir = 1;
    else if (eb[(k - 1) & (EE_N - 1)] == bEnd + 1) dir = -1;
    else return;
    for (int m = 1; m <= 12; m++)
        if (eb[(k - m) & (EE_N - 1)] != bEnd - dir * m) return;     /* 13 consecutive edges, one direction */
    uint32_t P = et[k & (EE_N - 1)] - et[(k - 12) & (EE_N - 1)];
    uint32_t Pprev = eeTurnP;
    eeTurnP = P;
    if (Pprev == 0) return;
    float ratio = (float)P / (float)Pprev;
    if (ratio < 0.97f || ratio > 1.03f) return;                    /* steady speed only */
    float d[12], mean = 0;
    for (int m = 0; m < 12; m++) {
        /* boundary bLow + m, bLow = the lower end of the turn */
        float f;
        if (dir > 0) {   /* edges k-12 .. k cross bEnd-12 .. bEnd */
            f = (float)(et[(k - 12 + m) & (EE_N - 1)] - et[(k - 12) & (EE_N - 1)]) / (float)P;
        } else {         /* edges k-12 .. k cross bEnd+12 .. bEnd: boundary bEnd+m crossed at edge k-m */
            f = (float)(et[k & (EE_N - 1)] - et[(k - m) & (EE_N - 1)]) / (float)P;
        }
        d[m] = 12.0f * f - (float)m;
        mean += d[m];
    }
    mean /= 12.0f;
    int32_t bLow = (dir > 0) ? bEnd - 12 : bEnd;
    for (int m = 0; m < 12; m++) {
        int idx = eeMod12(bLow + m);
        eeDev[idx] += eeCalRate * ((d[m] - mean) - eeDev[idx]);
    }
}

extern "C" void MC_EncEst_Step(real32_T vApplied, real32_T *wObs, real32_T *thObs, real32_T *wT1,
                               real32_T *wT12, int32_T *ticks, real32_T *edgeTime, int32_T *edgeIndex,
                               real32_T *calSpread)
{
    *wObs = 0; *thObs = 0; *wT1 = 0; *wT12 = 0; *ticks = 0; *edgeTime = 0; *edgeIndex = 0; *calSpread = 0;
    if (!eeReady) return;
    int32_t cnt; uint32_t n, tn;
    uint32_t et[EE_N]; int32_t eb[EE_N];
    noInterrupts();
    cnt = eeCount; n = eeN;
    tn = DWT->CYCCNT;                   /* no edge in the snapshot is later than this */
    for (uint32_t j = (n > 24) ? n - 24 : 0; j < n; j++) {   /* 8 new edges + 12 back + margin */
        et[j & (EE_N - 1)] = eeT[j & (EE_N - 1)];
        eb[j & (EE_N - 1)] = eeB[j & (EE_N - 1)];
    }
    interrupts();

    if (!eeStarted) {                   /* first step: angles start at 0 here */
        eeStarted = 1;
        eeC0 = cnt;
        eeSeen = n;
        eePrevStep = tn;
        eeT0 = tn;
        eeTh = 0; eeW = 0;
    }
    float Ts = (int32_t)(tn - eePrevStep) / EE_FCPU;
    eePrevStep = tn;
    if (Ts < 0) Ts = 0;
    if (Ts > 0.1f) Ts = 0.1f;

    float tsLast = 1.0f;
    if (n >= 1) tsLast = (int32_t)(tn - et[(n - 1) & (EE_N - 1)]) / EE_FCPU;

    /* online edge calibration from whole steady turns */
    uint32_t first = eeSeen;
    if (n - first > 8) first = n - 8;
    if (eeLearn) {
        for (uint32_t k = first; k < n; k++)
            if (k >= 13) eeLearnTurn(et, eb, k);
    }

    /* one-turn edge timing (as the Motor Encoder block) */
    float w12 = 0;
    if (n >= 13) {
        uint32_t t1 = et[(n - 1) & (EE_N - 1)], t0 = et[(n - 13) & (EE_N - 1)];
        int32_t db = eb[(n - 1) & (EE_N - 1)] - eb[(n - 13) & (EE_N - 1)];
        float dt = (t1 - t0) / EE_FCPU;
        if (dt > 0) w12 = db * eeRpc / dt;
        if (tsLast > 1.5f * dt / 12.0f) { float lim = eeRpc / tsLast; if (fabsf(w12) > lim) w12 = eeSgn(w12) * lim; }
        if (tsLast > eeStall) w12 = 0;
    }
    /* single-edge calibrated timing */
    float w1 = 0;
    if (n >= 2) {
        uint32_t t1 = et[(n - 1) & (EE_N - 1)], t0 = et[(n - 2) & (EE_N - 1)];
        int32_t b1 = eb[(n - 1) & (EE_N - 1)], b0 = eb[(n - 2) & (EE_N - 1)];
        float dt = (t1 - t0) / EE_FCPU;
        if (dt > 0 && b1 != b0) w1 = (eeRel(b1) - eeRel(b0)) * eeRpc / dt;
        if (tsLast > 1.5f * dt) { float lim = eeRpc / tsLast; if (fabsf(w1) > lim) w1 = eeSgn(w1) * lim; }
        if (tsLast > eeStall) w1 = 0;
    }

    /* observer: predict ... */
    if (eeModel) {
        float Veff;
        /* vApplied = the voltage applied over the last step (the block passes the previous input) */
        if (fabsf(eeW) > 0.3f) Veff = vApplied - eeVc * eeSgn(eeW);
        else Veff = (fabsf(vApplied) < eeVc) ? 0.0f : vApplied - eeVc * eeSgn(vApplied);
        eeW += Ts * (eeKw * Veff - eeW) / eeTau;
    }
    eeTh += eeW * Ts;
    /* ... and correct at every new edge with its exact angle and time */
    for (uint32_t k = first; k < n; k++) {
        uint32_t te = et[k & (EE_N - 1)];
        float age = (int32_t)(tn - te) / EE_FCPU;
        if (age < 0) age = 0;
        float r = eeRel(eb[k & (EE_N - 1)]) * eeRpc - (eeTh - eeW * age);
        float dl = (k >= 1 && k > n - 24) ?(te - et[(k - 1) & (EE_N - 1)]) / EE_FCPU : 0.05f;
        if (dl < 2e-4f) dl = 2e-4f;
        if (dl > 0.05f) dl = 0.05f;
        eeTh += eeAl * r;
        eeW += eeBe * r / dl;
    }
    eeSeen = n;
    if (n >= 1) {   /* the shaft is between the neighbouring boundaries of the last edge */
        int32_t bl = eb[(n - 1) & (EE_N - 1)];
        float lo = eeRel(bl - 1) * eeRpc, hi = eeRel(bl + 1) * eeRpc;
        if (eeTh > hi) eeTh = hi;
        if (eeTh < lo) eeTh = lo;
        if (tsLast > eeStall) eeW *= 0.9f;
    }

    *wObs = eeW;
    *thObs = eeTh;
    *wT1 = w1;
    *wT12 = w12;
    *ticks = cnt - eeC0;
    if (n >= 1) {
        /* time of the last edge since the first step [s] (an edge before it gives a small negative value) */
        *edgeTime = (float)(int32_t)(et[(n - 1) & (EE_N - 1)] - eeT0) / EE_FCPU;
        *edgeIndex = eb[(n - 1) & (EE_N - 1)] - eeC0;
    }
    float mx = 0;
    for (int i = 0; i < 12; i++) if (fabsf(eeDev[i]) > mx) mx = fabsf(eeDev[i]);
    *calSpread = mx;
}

extern "C" void MC_EncEst_Release(void)
{
    if (eeReady) {
        detachInterrupt(digitalPinToInterrupt(eePinA));
        detachInterrupt(digitalPinToInterrupt(eePinB));
        eeReady = 0;
    }
}
