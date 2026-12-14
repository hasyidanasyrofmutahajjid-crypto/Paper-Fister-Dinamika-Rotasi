/*
 * Akuisisi Deret Waktu Sudut theta(t) Pendulum Fisis dengan Rotary Encoder
 * Mikrokontroler: Arduino Uno / Nano
 * Pin Encoder   : Kanal A -> D2 (INT0), Kanal B -> D3 (INT1)
 * Resolusi      : 600 PPR (mode 2x/4x -> 1200 atau 2400 cacah/putaran)
 * Format Output : CSV -> waktu_ms,cacah,theta_rad
 *
 * Aturan ISR Modul Dinamika Rotasi:
 * 1. Variabel bersama wajib volatile.
 * 2. ISR hanya mencacah (tanpa floating point, tanpa Serial.print).
 * 3. Salin pencacah di loop() dengan interupsi dimatikan sesaat.
 */

const byte PIN_A = 2;
const byte PIN_B = 3;
const float PPR = 600.0; // Pulses Per Revolution
const unsigned int INTERVAL_MS = 20; // 50 Hz cuplik

volatile long cacah = 0;
unsigned long t_sebelumnya_ms = 0;

void bacaEncoderA() {
  bool a = digitalRead(PIN_A);
  bool b = digitalRead(PIN_B);
  cacah += (a == b) ? +1 : -1;
}

void bacaEncoderB() {
  bool a = digitalRead(PIN_A);
  bool b = digitalRead(PIN_B);
  cacah += (a != b) ? +1 : -1;
}

void setup() {
  Serial.begin(115200);
  pinMode(PIN_A, INPUT_PULLUP);
  pinMode(PIN_B, INPUT_PULLUP);

  attachInterrupt(digitalPinToInterrupt(PIN_A), bacaEncoderA, CHANGE);
  attachInterrupt(digitalPinToInterrupt(PIN_B), bacaEncoderB, CHANGE);

  Serial.println(F("# waktu_ms,cacah,theta_rad"));
  t_sebelumnya_ms = millis();
}

void loop() {
  unsigned long sekarang = millis();
  if (sekarang - t_sebelumnya_ms >= INTERVAL_MS) {
    t_sebelumnya_ms += INTERVAL_MS;

    noInterrupts();
    long n = cacah;
    interrupts();

    float theta = 2.0 * PI * n / (4.0 * PPR);
    Serial.print(sekarang);
    Serial.print(',');
    Serial.print(n);
    Serial.print(',');
    Serial.println(theta, 5);
  }
}
