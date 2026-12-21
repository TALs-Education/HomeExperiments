/* FastLoop - high-rate motor control lab for the MotorControl shield (UNO R4 Minima).
 *
 * A timer interrupt runs the control loop at a chosen rate (up to 20 kHz).
 * Four speed estimators are computed side by side on every tick so they can be
 * compared on the same run; the controller uses the selected one:
 *   est 0  M method: count difference over a window of tw ms
 *   est 1  T method over one motor turn (12 edges, as the Simulink Motor Encoder block)
 *   est 2  T method over the last edge only, with per-edge position calibration
 *   est 3  event-driven alpha-beta observer: model prediction every tick, corrected
 *          at every encoder edge with its exact (calibrated) angle and time stamp
 * Edge time stamps use the 48 MHz cycle counter (DWT->CYCCNT).
 *
 * Serial commands (one per line, 115200 or any baud, native USB):
 *   S <key> <value>   set a parameter (see '?')
 *   G                 run the profile; prints "BEGIN ...", streams binary records,
 *                     then a type-9 record and "END ..." with timing statistics
 *   C                 calibrate edge positions (open loop 3 V, 1.6 s), prints the table
 *   Z                 clear the calibration      D  print the calibration
 *   X                 stop now                   ?  print parameters
 * Binary records start with 0xA5 and a type byte:
 *   type 1 (44 bytes): uint16 isrCycles, uint32 tick, float r, V, thRaw, thObs, wM, wT12, wT1, wObs, wSel
 *   type 2 (12 bytes): uint16 0, uint32 edge time [cycles], int32 edge boundary index
 *   type 9 (4 bytes) : end of run
 * Safety: the motor stops at the end of the profile, on 'X', when the PC closes the
 * port (DTR low), and after 8 s at most.
 */
#include <Arduino.h>
#include "FspTimer.h"
#include "pwm.h"

#define PIN_A  2
#define PIN_B  3
#define PIN_PH 4
#define PIN_EN 5

static const float VSUP = 5.0f;
static const float CPR = 12.0f;          // edges per motor turn (3 lines, 4x)
static const float FCPU = 48.0e6f;

PwmOut pwm(PIN_EN);
FspTimer ctl;
static bool ctlOpen = false;

// ---------------- parameters ----------------
struct Params {
  float mode = 0;     // 0 speed PI, 1 position PID, 2 open loop
  float prof = 0;     // profile (see refAt)
  float fs = 1000;    // loop rate [Hz]
  float est = 3;      // estimator used by the controller
  float kp = 0.15f, ki = 7.5f, kd = 0.0f, v0 = 0.2f;
  float al = 0.5f, be = 0.15f, km = 1.0f;   // observer: alpha, beta, model on/off
  float tw = 5.0f;    // M-method window [ms]
  float tf = 0.0f;    // extra first-order filter on the selected speed [s]
  float lhz = 1000;   // log rate [Hz]
  float ov = 3.0f;    // open-loop voltage [V]
  float dur = 2.0f;   // open-loop duration [s]
  float gear = 29.86f;
  float kw = 7.45f, tau = 0.020f, vc = 0.22f;   // motor model (output shaft)
  float edges = 1;    // stream edge records
  float wd = 0;       // host watchdog [s]: stop if no byte arrives from the PC for this long (0 = off)
} p;

struct Key { const char *name; float *v; };
static Key keys[] = {
  {"mode", &p.mode}, {"prof", &p.prof}, {"fs", &p.fs}, {"est", &p.est},
  {"kp", &p.kp}, {"ki", &p.ki}, {"kd", &p.kd}, {"v0", &p.v0},
  {"al", &p.al}, {"be", &p.be}, {"km", &p.km}, {"tw", &p.tw}, {"tf", &p.tf},
  {"lhz", &p.lhz}, {"ov", &p.ov}, {"dur", &p.dur}, {"gear", &p.gear},
  {"kw", &p.kw}, {"tau", &p.tau}, {"vc", &p.vc}, {"edges", &p.edges}, {"wd", &p.wd}};
static const int NKEYS = sizeof(keys) / sizeof(keys[0]);

// ---------------- encoder (edge interrupt) ----------------
#define EH 32
volatile int32_t encCount = 0;
volatile uint32_t edgeN = 0;
volatile uint32_t edgeT[EH];
volatile int32_t edgeB[EH];
// calibration capture reuses the log buffer (no logging during calibration)
#define RB 16384
static uint8_t rb[RB];
#define CALN (RB / 8)
static uint32_t *const calT = (uint32_t *)rb;
static int32_t *const calB = (int32_t *)(rb + RB / 2);
volatile bool calCapture = false;
volatile uint16_t calIdx = 0;
static float dev[12];                     // edge position deviation [counts]

static inline void encEdge(int8_t d) {
  uint32_t t = DWT->CYCCNT;
  d = (int8_t)-d;                         // V > 0 (PH low) counts up, as the Simulink block
  int32_t c = encCount + d;
  encCount = c;
  int32_t b = (d > 0) ? c : c + 1;        // boundary crossed (same label both directions)
  uint32_t k = edgeN & (EH - 1);
  edgeT[k] = t;
  edgeB[k] = b;
  edgeN = edgeN + 1;
  if (calCapture && calIdx < CALN) { calT[calIdx] = t; calB[calIdx] = b; calIdx = calIdx + 1; }
}
void isrA() {
  int a = digitalRead(PIN_A), b = digitalRead(PIN_B);
  encEdge((a == HIGH) ? ((b == LOW) ? 1 : -1) : ((b == HIGH) ? 1 : -1));
}
void isrB() {
  int a = digitalRead(PIN_A), b = digitalRead(PIN_B);
  encEdge((b == HIGH) ? ((a == HIGH) ? 1 : -1) : ((a == LOW) ? 1 : -1));
}

static inline int mod12(int32_t b) { int m = (int)(b % 12); return m < 0 ? m + 12 : m; }
static int32_t cnt0 = 0;                  // count at run start (the count runs from power-up)
// edge position relative to the run start [counts], integer part first for float precision
static inline float relPos(int32_t b) { return (float)(b - cnt0) + dev[mod12(b)]; }
static inline float sgnf(float x) { return (x > 0) ? 1.0f : ((x < 0) ? -1.0f : 0.0f); }

// ---------------- output ----------------
static void setMotor(float V) {
  if (V > VSUP) V = VSUP;
  if (V < -VSUP) V = -VSUP;
  digitalWrite(PIN_PH, (V < 0) ? HIGH : LOW);
  pwm.pulse_perc(fabsf(V) / VSUP * 100.0f);
}

// ---------------- log ring buffer ----------------
static volatile uint32_t rbHead = 0, rbTail = 0, rbDrop = 0;
static void rbPush(const void *src, uint32_t n) {
  uint32_t h = rbHead, t = rbTail;
  if (RB - (h - t) < n) { rbDrop += n; return; }
  const uint8_t *s = (const uint8_t *)src;
  for (uint32_t i = 0; i < n; i++) rb[(h + i) & (RB - 1)] = s[i];
  rbHead = h + n;
}
struct __attribute__((packed)) Rec1 {
  uint8_t s, ty; uint16_t isr; uint32_t tick;
  float r, V, thRaw, thObs, wM, wT12, wT1, wObs, wSel;
};
struct __attribute__((packed)) Rec2 { uint8_t s, ty; uint16_t z; uint32_t t; int32_t b; };

// ---------------- run state (control interrupt) ----------------
static volatile bool running = false, runDone = false, calRun = false;
static volatile uint32_t tick = 0, nTicks = 0, logDiv = 1;
static float Ts = 0.001f, RPC = 0.0f;
static int32_t cntHist[256];
static float I = 0, Vout = 0, thObs = 0, wObs = 0, wFilt = 0;
static uint32_t lastSeen = 0, startCyc = 0, prevCyc = 0;

static volatile uint32_t isrMax = 0, isrSum = 0, overruns = 0;
// tick period statistics [cycles] (jitter of the control interrupt)
static volatile uint32_t perMin = 0xFFFFFFFF, perMax = 0;
static volatile double perSum = 0, perSum2 = 0;
static volatile uint32_t perN = 0;
static volatile bool wdStop = false;
static uint32_t lastRxMs = 0;
static int mode, prof, est;

static float profileDur() {
  if (calRun) return 1.6f;
  switch (prof) {
    case 0: return 2.5f;   // speed steps 5/20 rad/s
    case 1: return 2.0f;   // low-speed steps 1/3 rad/s
    case 2: return 2.0f;   // position steps 0/180 deg
    case 3: return p.dur;  // open loop constant voltage
    case 4: return 1.4f;   // small position steps 0/10 deg
    case 5: return 1.5f;   // small speed steps 10/12 rad/s (no voltage saturation)
    default: return 1.0f;
  }
}
static float refAt(float t) {
  if (calRun) return 3.0f;
  switch (prof) {
    case 0: return (((int)(t / 0.5f)) % 2) ? 20.0f : 5.0f;
    case 1: return (((int)(t / 0.5f)) % 2) ? 3.0f : 1.0f;
    case 2: return (t < 0.2f) ? 0.0f : ((((int)((t - 0.2f) / 0.6f)) % 2) ? 0.0f : (float)PI);
    case 3: return p.ov;
    case 4: return (t < 0.2f) ? 0.0f : ((((int)((t - 0.2f) / 0.4f)) % 2) ? 0.0f : 0.174533f);
    case 5: return (t >= 0.5f && t < 1.0f) ? 12.0f : 10.0f;
    default: return 0.0f;
  }
}

static void stopRun() {
  running = false;
  calCapture = false;
  setMotor(0.0f);
  Vout = 0;
}

void ctlIsr(timer_callback_args_t *) {
  uint32_t c0 = DWT->CYCCNT;
  if (!running) return;
  if (tick > 0) {
    uint32_t per = c0 - prevCyc;
    if (per > (uint32_t)(1.5f * Ts * FCPU)) overruns = overruns + 1;
    if (per < perMin) perMin = per;
    if (per > perMax) perMax = per;
    perSum = perSum + (double)per; perSum2 = perSum2 + (double)per * (double)per; perN = perN + 1;
  }
  prevCyc = c0;

  // snapshot of the encoder
  int32_t cnt; uint32_t n, tn; uint32_t et[EH]; int32_t eb[EH];
  noInterrupts();
  cnt = encCount; n = edgeN;
  tn = DWT->CYCCNT;                       // "now": no edge in the snapshot is later than this
  for (uint32_t j = (n > 16) ? n - 16 : 0; j < n; j++) { et[j & (EH - 1)] = edgeT[j & (EH - 1)]; eb[j & (EH - 1)] = edgeB[j & (EH - 1)]; }
  interrupts();

  float t = tick * Ts;
  float thRaw = (cnt - cnt0) * RPC;       // relative to the run start

  // M method
  cntHist[tick & 255] = cnt;
  int Nw = (int)(p.tw * 1e-3f * p.fs + 0.5f);
  if (Nw < 1) Nw = 1;
  if (Nw > 255) Nw = 255;
  float wM = (tick >= (uint32_t)Nw) ? (cnt - cntHist[(tick - Nw) & 255]) * RPC / (Nw * Ts) : 0.0f;

  // T methods
  float wT12 = 0, wT1 = 0;
  float tsLast = 1.0f;
  if (n >= 1) tsLast = (int32_t)(tn - et[(n - 1) & (EH - 1)]) / FCPU;
  if (n >= 13) {
    uint32_t t1 = et[(n - 1) & (EH - 1)], t0 = et[(n - 13) & (EH - 1)];
    int32_t db = eb[(n - 1) & (EH - 1)] - eb[(n - 13) & (EH - 1)];
    float dt = (t1 - t0) / FCPU;
    if (dt > 0) wT12 = db * RPC / dt;
    float expct = dt / 12.0f;
    if (tsLast > 1.5f * expct) { float lim = RPC / tsLast; if (fabsf(wT12) > lim) wT12 = sgnf(wT12) * lim; }
    if (tsLast > 0.1f) wT12 = 0;
  }
  if (n >= 2) {
    uint32_t t1 = et[(n - 1) & (EH - 1)], t0 = et[(n - 2) & (EH - 1)];
    int32_t b1 = eb[(n - 1) & (EH - 1)], b0 = eb[(n - 2) & (EH - 1)];
    float dt = (t1 - t0) / FCPU;
    if (dt > 0 && b1 != b0) wT1 = (relPos(b1) - relPos(b0)) * RPC / dt;
    if (tsLast > 1.5f * dt) { float lim = RPC / tsLast; if (fabsf(wT1) > lim) wT1 = sgnf(wT1) * lim; }
    if (tsLast > 0.1f) wT1 = 0;
  }

  // observer: predict ...
  if (p.km > 0.5f) {
    float Veff;
    if (fabsf(wObs) > 0.3f) Veff = Vout - p.vc * sgnf(wObs);
    else Veff = (fabsf(Vout) < p.vc) ? 0.0f : Vout - p.vc * sgnf(Vout);
    wObs += Ts * (p.kw * Veff - wObs) / p.tau;
  }
  thObs += wObs * Ts;
  // ... and correct at every new edge
  uint32_t first = lastSeen;
  if (n - first > 8) first = n - 8;
  for (uint32_t k = first; k < n; k++) {
    uint32_t te = et[k & (EH - 1)];
    float age = (int32_t)(tn - te) / FCPU;
    if (age < 0) age = 0;
    float ph = relPos(eb[k & (EH - 1)]) * RPC;
    float r = ph - (thObs - wObs * age);
    float dl = (k >= 1) ? (te - et[(k - 1) & (EH - 1)]) / FCPU : 0.05f;
    if (dl < 2e-4f) dl = 2e-4f;
    if (dl > 0.05f) dl = 0.05f;
    thObs += p.al * r;
    wObs += p.be * r / dl;
  }
  lastSeen = n;
  if (n >= 1) {   // the shaft is between the neighbouring boundaries of the last edge
    int32_t bl = eb[(n - 1) & (EH - 1)];
    float lo = relPos(bl - 1) * RPC, hi = relPos(bl + 1) * RPC;
    // limit the angle only: halving the speed here biased the estimate at high loop rates,
    // where the observer meets the bound many times between two edges
    if (thObs > hi) thObs = hi;
    if (thObs < lo) thObs = lo;
    if (tsLast > 0.1f) wObs *= 0.9f;
  }

  float wSel = (est == 0) ? wM : (est == 1) ? wT12 : (est == 2) ? wT1 : wObs;
  if (p.tf > 0) { wFilt += Ts / (p.tf + Ts) * (wSel - wFilt); wSel = wFilt; }
  float thSel = (est == 3) ? thObs : thRaw;

  // controller
  float r = refAt(t), V = 0;
  if (mode == 2 || calRun) {
    V = r;
  } else {
    float e, u;
    if (mode == 0) { e = r - wSel; u = p.kp * e + I; }
    else           { e = r - thSel; u = p.kp * e - p.kd * wSel + I; }
    V = (u != 0.0f) ? u + p.v0 * sgnf(u) : 0.0f;
    if (V > VSUP) V = VSUP;
    if (V < -VSUP) V = -VSUP;
    if (fabsf(V) < VSUP || sgnf(e) != sgnf(V)) I += p.ki * e * Ts;
  }
  if (t >= profileDur()) V = 0;
  setMotor(V);
  Vout = V;

  // log
  if (!calRun) {
    if (p.edges > 0.5f) {
      for (uint32_t k = first; k < n; k++) {
        Rec2 q = {0xA5, 2, 0, et[k & (EH - 1)] - startCyc, eb[k & (EH - 1)] - cnt0};
        rbPush(&q, sizeof(q));
      }
    }
    if ((tick % logDiv) == 0) {
      uint32_t cyc = DWT->CYCCNT - c0;
      Rec1 q = {0xA5, 1, (uint16_t)(cyc > 65535 ? 65535 : cyc), tick, r, V, thRaw, thObs, wM, wT12, wT1, wObs, wSel};
      rbPush(&q, sizeof(q));
    }
  }

  uint32_t cyc = DWT->CYCCNT - c0;
  if (cyc > isrMax) isrMax = cyc;
  isrSum += cyc;
  tick = tick + 1;
  if (tick >= nTicks) { stopRun(); runDone = !calRun; }
}

static bool startRun(bool calibrate) {
  if (running) return false;
  if (p.fs < 50) p.fs = 50;
  if (p.fs > 20000) p.fs = 20000;
  Ts = 1.0f / p.fs;
  RPC = 2.0f * (float)PI / (CPR * p.gear);
  mode = (int)p.mode; prof = (int)p.prof; est = (int)p.est;
  calRun = calibrate;
  float d = profileDur();
  if (d > 8.0f) d = 8.0f;
  nTicks = (uint32_t)(d * p.fs) + 1;
  logDiv = (uint32_t)(p.fs / p.lhz + 0.5f);
  if (logDiv < 1) logDiv = 1;
  // reset state
  // keep the edge count running (the calibration table is indexed by it); take the start values
  uint32_t n0;
  noInterrupts();
  cnt0 = encCount; n0 = edgeN;
  interrupts();
  for (int i = 0; i < 256; i++) cntHist[i] = cnt0;
  I = 0; Vout = 0; thObs = 0; wObs = 0; wFilt = 0; lastSeen = n0;
  isrMax = 0; isrSum = 0; overruns = 0; rbDrop = 0; tick = 0; runDone = false;
  perMin = 0xFFFFFFFF; perMax = 0; perSum = 0; perSum2 = 0; perN = 0; wdStop = false;
  lastRxMs = millis();
  if (calibrate) { calIdx = 0; }
  // (re)start the control timer at the requested rate
  if (ctlOpen) { ctl.stop(); ctl.end(); ctlOpen = false; }
  uint8_t type = 0;
  int8_t ch = FspTimer::get_available_timer(type);
  if (ch < 0) { ch = FspTimer::get_available_timer(type, true); }
  if (ch < 0) return false;
  if (!ctl.begin(TIMER_MODE_PERIODIC, type, ch, p.fs, 0.0f, ctlIsr)) return false;
  ctl.setup_overflow_irq(10);              // above USB (12), below the encoder edges (8)
  ctl.open();
  startCyc = DWT->CYCCNT;
  prevCyc = startCyc;
  running = true;
  ctl.start();
  ctlOpen = true;
  return true;
}

static void calibrateEdges() {
  for (int i = 0; i < 12; i++) dev[i] = 0;
  if (!startRun(true)) { Serial.println("ERR timer"); return; }
  uint32_t t0 = millis();
  while (running && millis() - t0 < 400) {}
  calIdx = 0;
  calCapture = true;
  while (running) { if (!Serial) stopRun(); }
  calCapture = false;
  // positions of the 12 boundaries relative to boundary index 0, over whole forward turns
  double acc[12] = {0}; int nw = 0;
  for (int s = 0; s + 12 < calIdx; s++) {
    if (mod12(calB[s]) != 0 || calB[s + 12] - calB[s] != 12) continue;
    bool ok = true;
    for (int m = 1; m <= 12; m++) if (calB[s + m] - calB[s + m - 1] != 1) { ok = false; break; }
    if (!ok) continue;
    double P = (double)(uint32_t)(calT[s + 12] - calT[s]);
    for (int m = 0; m < 12; m++) acc[m] += 12.0 * (double)(uint32_t)(calT[s + m] - calT[s]) / P - m;
    nw++;
  }
  if (nw < 5) { Serial.print("ERR calibration: only "); Serial.print(nw); Serial.println(" turns"); return; }
  double mean = 0;
  for (int m = 0; m < 12; m++) mean += acc[m] / nw;
  mean /= 12;
  for (int m = 0; m < 12; m++) dev[m] = (float)(acc[m] / nw - mean);
  Serial.print("CAL turns "); Serial.print(nw); Serial.print(" edges "); Serial.println(calIdx);
}

static void printDev() {
  Serial.print("DEV");
  for (int m = 0; m < 12; m++) { Serial.print(' '); Serial.print(dev[m], 4); }
  Serial.println();
}
static void printParams() {
  for (int i = 0; i < NKEYS; i++) { Serial.print(keys[i].name); Serial.print('='); Serial.print(*keys[i].v, 5); Serial.print(' '); }
  Serial.println();
}

static char line[96];
static int lineLen = 0;
static void handleLine(char *s) {
  while (*s == ' ') s++;
  char c = s[0];
  if (c == 'S') {
    // newlib-nano's sscanf has no %f: split by hand and use strtod
    char *k = s + 1;
    while (*k == ' ') k++;
    char *sp = strchr(k, ' ');
    if (sp) {
      *sp = 0;
      char *endp;
      float v = (float)strtod(sp + 1, &endp);
      if (endp != sp + 1) {
        for (int i = 0; i < NKEYS; i++) if (!strcmp(k, keys[i].name)) { *keys[i].v = v; Serial.println("OK"); return; }
      }
    }
    Serial.println("ERR param");
  } else if (c == 'G') {
    if (startRun(false)) {
      Serial.print("BEGIN fs "); Serial.print(p.fs, 1); Serial.print(" ticks "); Serial.print(nTicks);
      Serial.print(" logdiv "); Serial.print(logDiv); Serial.print(" c0mod "); Serial.println(mod12(cnt0));
    } else Serial.println("ERR start");
  } else if (c == 'C') { calibrateEdges(); printDev(); }
  else if (c == 'Z') { for (int i = 0; i < 12; i++) dev[i] = 0; printDev(); }
  else if (c == 'D') printDev();
  else if (c == 'X') { stopRun(); Serial.println("STOPPED"); }
  else if (c == '?') printParams();
}

void setup() {
  pinMode(PIN_PH, OUTPUT);
  digitalWrite(PIN_PH, LOW);
  pwm.begin(20000.0f, 0.0f);
  pinMode(PIN_A, INPUT);
  pinMode(PIN_B, INPUT);
  attachInterrupt(digitalPinToInterrupt(PIN_A), isrA, CHANGE);
  attachInterrupt(digitalPinToInterrupt(PIN_B), isrB, CHANGE);
  // encoder edges get the highest priority so their time stamps are exact: find the ICU
  // pin-interrupt slots (events ICU_IRQ0..15) and raise them from the core default 12 to 8
  for (int i = 0; i < 32; i++) {
    uint32_t ev = R_ICU->IELSR[i] & 0x1FF;
    if (ev >= ELC_EVENT_ICU_IRQ0 && ev <= ELC_EVENT_ICU_IRQ15) NVIC_SetPriority((IRQn_Type)i, 8);
  }
  CoreDebug->DEMCR |= CoreDebug_DEMCR_TRCENA_Msk;
  DWT->CYCCNT = 0;
  DWT->CTRL |= DWT_CTRL_CYCCNTENA_Msk;
  Serial.begin(115200);
  for (int i = 0; i < 12; i++) dev[i] = 0;
}

void loop() {
  // safety: host gone -> stop
  if (running && !Serial) stopRun();
  // safety: host alive but silent (hung program) -> stop after p.wd seconds without a byte
  if (running && !calRun && p.wd > 0 && (millis() - lastRxMs) > (uint32_t)(p.wd * 1000.0f)) {
    wdStop = true; stopRun(); runDone = true;
  }

  // stream the log
  uint32_t h = rbHead, t = rbTail;
  if (h != t && Serial) {
    uint8_t tmp[256];
    uint32_t n = h - t;
    if (n > sizeof(tmp)) n = sizeof(tmp);
    for (uint32_t i = 0; i < n; i++) tmp[i] = rb[(t + i) & (RB - 1)];
    size_t w = Serial.write(tmp, n);
    rbTail = t + w;
  } else if (runDone && h == t) {
    runDone = false;
    uint8_t endRec[4] = {0xA5, 9, 0, 0};
    Serial.write(endRec, 4);
    float ticks = (tick > 0) ? (float)tick : 1.0f;
    Serial.print("\nEND ticks "); Serial.print(tick);
    Serial.print(" isrMaxUs "); Serial.print(isrMax / 48.0f, 2);
    Serial.print(" isrMeanUs "); Serial.print(isrSum / ticks / 48.0f, 2);
    Serial.print(" load% "); Serial.print(isrSum / ticks / 48.0f * p.fs / 1e4f, 2);
    Serial.print(" overruns "); Serial.print(overruns);
    Serial.print(" dropped "); Serial.print(rbDrop);
    float n = (perN > 0) ? (float)perN : 1.0f;
    double m = perSum / n;
    double var = perSum2 / n - m * m;
    Serial.print(" perMeanUs "); Serial.print((float)(m / 48.0), 3);
    Serial.print(" perMinUs "); Serial.print(perN ? perMin / 48.0f : 0.0f, 3);
    Serial.print(" perMaxUs "); Serial.print(perMax / 48.0f, 3);
    Serial.print(" perStdUs "); Serial.print((float)(sqrt(var > 0 ? var : 0) / 48.0), 3);
    Serial.print(" wdStop "); Serial.println(wdStop ? 1 : 0);
  }

  // commands
  while (Serial.available()) {
    char ch = (char)Serial.read();
    lastRxMs = millis();
    if (ch == '\n' || ch == '\r') {
      if (lineLen > 0) { line[lineLen] = 0; handleLine(line); lineLen = 0; }
    } else if (lineLen < (int)sizeof(line) - 1) line[lineLen++] = ch;
  }
}
