/*
 * Akuisisi Periode Pendulum Fisis Batang dengan Sensor Photogate / IR
 * Mikrokontroler: Arduino Uno / Nano
 * Pin Sensor    : D2 (INT0) - aktif LOW/FALLING saat batang melintasi titik setimbang
 * Format Output : CSV -> d_m,ayunan_ke,periode_s,dt_blok_us
 *
 * Catatan Rantai Pengukuran:
 * - Satu periode penuh (T) terjadi setiap 2 kali batang melintasi titik terendah
 *   (gerak bolak-balik lengkap).
 * - ISR hanya mencatat timestamp micros() (tanpa Serial.print atau float).
 */

const byte PIN_PHOTOGATE = 2; // INT0 pada Arduino Uno/Nano
const float D_POROS_M = 0.200; // Ubah sesuai posisi lubang poros d (meter)
const unsigned long DEBOUNCE_US = 30000UL; // 30 ms anti-pantulan sinyal
const int MAX_AYUNAN = 10;

volatile unsigned long t_lintas_us = 0;
volatile unsigned long t_blok_awal_us = 0;
volatile unsigned long dt_blok_terakhir_us = 0;
volatile bool ada_lintas_baru = false;

int hitung_lintasan = 0;
int ayunan_ke = 0;
unsigned long t_awal_periode_us = 0;

void isrPhotogate() {
  unsigned long sekarang = micros();
  bool terhalang = (digitalRead(PIN_PHOTOGATE) == LOW);

  if (terhalang) {
    if (sekarang - t_lintas_us > DEBOUNCE_US) {
      t_lintas_us = sekarang;
      t_blok_awal_us = sekarang;
      ada_lintas_baru = true;
    }
  } else {
    if (t_blok_awal_us > 0) {
      dt_blok_terakhir_us = sekarang - t_blok_awal_us;
    }
  }
}

void setup() {
  Serial.begin(115200);
  pinMode(PIN_PHOTOGATE, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(PIN_PHOTOGATE), isrPhotogate, CHANGE);

  Serial.println(F("# d_m,ayunan_ke,periode_s,dt_blok_us"));
}

void loop() {
  if (ada_lintas_baru) {
    noInterrupts();
    unsigned long t_cap = t_lintas_us;
    unsigned long dt_blok = dt_blok_terakhir_us;
    ada_lintas_baru = false;
    interrupts();

    hitung_lintasan++;

    // Setiap 2 lintasan = 1 periode penuh T
    if (hitung_lintasan == 1) {
      t_awal_periode_us = t_cap;
    } else if (hitung_lintasan % 2 == 1) {
      ayunan_ke++;
      double periode_s = (t_cap - t_awal_periode_us) * 1e-6;
      t_awal_periode_us = t_cap;

      Serial.print(D_POROS_M, 4);
      Serial.print(',');
      Serial.print(ayunan_ke);
      Serial.print(',');
      Serial.print(periode_s, 6);
      Serial.print(',');
      Serial.println(dt_blok);

      if (ayunan_ke >= MAX_AYUNAN) {
        Serial.println(F("# Selesai 10 ayunan. Reset untuk posisi d berikutnya."));
        while (true) {
          delay(1000);
        }
      }
    }
  }
}
