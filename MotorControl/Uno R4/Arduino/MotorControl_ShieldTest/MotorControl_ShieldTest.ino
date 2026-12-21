/* T02 - MotorControl shield test, UNO R4 Minima

   Send one letter over Serial (115200):
     l  LEDs: fade red D9, green D10, blue D11 one after another
     L  all three LEDs on (constant)     o  all LEDs off
     p  Potentiometer A0: 20 readings at 10 Hz
     i  I2C scan (VL53L4CX expected at 0x29)
     e  Encoder D2/D3: print counts for 5 s (turn the shaft by hand)
     m  Motor: +60% 1.5 s, stop, -60% 1.5 s, stop; prints counts and speed
     a  run l, p, i, m in sequence
     ?  this menu

   Pins as on MotorControl_PCB_V01: PHASE D4 (D6 with DRV8837 jumper), PWM D5.
*/
#include <Wire.h>

#define ENC_A 2
#define ENC_B 3
#define PHASE_PIN 4
#define PWM_PIN 5
#define LED_R 9
#define LED_G 10
#define LED_B 11
#define POT_PIN A0

#define ENC_CPR 12      // encoder counts per motor revolution (both edges, both channels)
#define GEAR_RATIO 30

volatile long encCount = 0;

void isrA() {
  bool a = digitalRead(ENC_A), b = digitalRead(ENC_B);
  encCount += (a == b) ? 1 : -1;
}
void isrB() {
  bool a = digitalRead(ENC_A), b = digitalRead(ENC_B);
  encCount += (a != b) ? 1 : -1;
}

long readCount() {
  noInterrupts();
  long c = encCount;
  interrupts();
  return c;
}

void motor(float u) {           // u in [-1, 1]
  u = constrain(u, -1.0f, 1.0f);
  digitalWrite(PHASE_PIN, u < 0 ? HIGH : LOW);
  analogWrite(PWM_PIN, int(fabsf(u) * 255));
}

void menu() {
  Serial.println("T02 shield test: l=LED fade L=LEDs on o=LEDs off p=pot i=I2C e=encoder m=motor a=all ?=menu");
}

void testLEDs() {
  Serial.println("[LED] red D9, green D10, blue D11 fade up/down");
  int pins[3] = {LED_R, LED_G, LED_B};
  const char *names[3] = {"red", "green", "blue"};
  for (int k = 0; k < 3; k++) {
    Serial.print("[LED] "); Serial.println(names[k]);
    for (int v = 0; v <= 255; v += 5) { analogWrite(pins[k], v); delay(8); }
    for (int v = 255; v >= 0; v -= 5) { analogWrite(pins[k], v); delay(8); }
    analogWrite(pins[k], 0);
  }
  Serial.println("[LED] done");
}

void testPot() {
  Serial.println("[POT] A0, 20 samples @10 Hz - turn the knob");
  int mn = 1023, mx = 0;
  for (int k = 0; k < 20; k++) {
    int r = analogRead(POT_PIN);
    mn = min(mn, r); mx = max(mx, r);
    Serial.print("pot_raw:"); Serial.print(r);
    Serial.print(" , pot_V:"); Serial.println(r * 5.0f / 1023.0f, 3);
    delay(100);
  }
  Serial.print("[POT] min="); Serial.print(mn); Serial.print(" max="); Serial.println(mx);
}

void testI2C() {
  Serial.println("[I2C] scanning 0x08-0x77");
  int found = 0;
  for (uint8_t addr = 0x08; addr < 0x78; addr++) {
    Wire.beginTransmission(addr);
    if (Wire.endTransmission() == 0) {
      Serial.print("[I2C] device at 0x"); Serial.print(addr, HEX);
      if (addr == 0x29) Serial.print("  (VL53L4CX)");
      Serial.println();
      found++;
    }
  }
  Serial.print("[I2C] found "); Serial.println(found);
}

void testEncoder() {
  Serial.println("[ENC] 5 s - turn the shaft by hand");
  long last = readCount();
  for (int k = 0; k < 10; k++) {
    delay(500);
    long c = readCount();
    Serial.print("enc_count:"); Serial.print(c);
    Serial.print(" , d:"); Serial.println(c - last);
    last = c;
  }
  Serial.print("[ENC] A="); Serial.print(digitalRead(ENC_A));
  Serial.print(" B="); Serial.println(digitalRead(ENC_B));
}

// run motor for ms milliseconds, report output-shaft speed every 100 ms
void motorPhase(float u, unsigned long ms) {
  motor(u);
  long c0 = readCount();
  unsigned long t0 = millis(), tl = t0;
  long cl = c0;
  while (millis() - t0 < ms) {
    if (millis() - tl >= 100) {
      long c = readCount();
      float dt = (millis() - tl) / 1000.0f;
      float rads = (c - cl) * TWO_PI / (ENC_CPR * GEAR_RATIO) / dt;
      Serial.print("u:"); Serial.print(u, 2);
      Serial.print(" , count:"); Serial.print(c);
      Serial.print(" , out_rad_s:"); Serial.println(rads, 2);
      tl = millis(); cl = c;
    }
  }
  motor(0);
  Serial.print("[MOT] u="); Serial.print(u, 2);
  Serial.print(" counts="); Serial.println(readCount() - c0);
  delay(500);
}

void testMotor() {
  Serial.println("[MOT] +60% / -60% for 1.5 s each");
  motorPhase(+0.6f, 1500);
  motorPhase(-0.6f, 1500);
  Serial.println("[MOT] done");
}

void setup() {
  pinMode(LED_BUILTIN, OUTPUT);
  pinMode(PHASE_PIN, OUTPUT);
  pinMode(PWM_PIN, OUTPUT);
  motor(0);
  pinMode(ENC_A, INPUT);
  pinMode(ENC_B, INPUT);
  attachInterrupt(digitalPinToInterrupt(ENC_A), isrA, CHANGE);
  attachInterrupt(digitalPinToInterrupt(ENC_B), isrB, CHANGE);
  Wire.begin();
  Serial.begin(115200);
  unsigned long t0 = millis();
  while (!Serial && (millis() - t0) < 3000) {}
  Serial.println("T02 BOOT");
  menu();
}

void loop() {
  if (Serial.available()) {
    char c = Serial.read();
    switch (c) {
      case 'l': testLEDs(); break;
      case 'p': testPot(); break;
      case 'i': testI2C(); break;
      case 'e': testEncoder(); break;
      case 'm': testMotor(); break;
      case 'L': analogWrite(LED_R, 255); analogWrite(LED_G, 255); analogWrite(LED_B, 255);
                Serial.println("[LED] all ON"); break;
      case 'o': analogWrite(LED_R, 0); analogWrite(LED_G, 0); analogWrite(LED_B, 0);
                Serial.println("[LED] all OFF"); break;
      case 'a': testLEDs(); testPot(); testI2C(); testMotor(); break;
      case '?': menu(); break;
      default: break;
    }
  }
}
