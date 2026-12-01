// Conductivity probe for the salt-pulse test.
// 2 electrodes ~5 mm apart. one to pin 7, one through 1k to pin 8, A0 reads the middle.
// flips polarity each read so the electrodes don't plate. prints t_s,reading at 20 Hz.

const int PIN_A = 7;
const int PIN_B = 8;
const int SENSE = A0;
const unsigned long PERIOD_MS = 50;   // 20 Hz

unsigned long t0;

int readOnce(bool flip) {
  digitalWrite(PIN_A, flip ? HIGH : LOW);
  digitalWrite(PIN_B, flip ? LOW : HIGH);
  delayMicroseconds(200);
  int v = analogRead(SENSE);
  digitalWrite(PIN_A, LOW);
  digitalWrite(PIN_B, LOW);
  return flip ? v : 1023 - v;   // same sign both ways
}

void setup() {
  pinMode(PIN_A, OUTPUT);
  pinMode(PIN_B, OUTPUT);
  Serial.begin(115200);
  Serial.println("t_s,reading");
  t0 = millis();
}

void loop() {
  static unsigned long next = 0;
  unsigned long now = millis();
  if (now < next) return;
  next = now + PERIOD_MS;
  // average 8 pairs to cut noise
  long sum = 0;
  for (int i = 0; i < 8; i++) {
    sum += readOnce(true);
    sum += readOnce(false);
  }
  float reading = sum / 16.0;
  Serial.print((now - t0) / 1000.0, 3);
  Serial.print(",");
  Serial.println(reading, 2);
}
