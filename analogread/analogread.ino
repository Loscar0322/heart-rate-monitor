// analogread.ino - Arduino 端：讀取紅外光感測器並送出時間戳與 ADC 值
//
// 每行格式：micros,adc，例如 1234560,617。
// micros() 是 Arduino 實際取樣時刻，約每 70 分鐘回捲一次，由 Python 端處理。
//
// 取樣頻率可調整：電腦送一行 "R<Hz>"（例如 R200）就改成該取樣率，預設 100 Hz。
// 範圍 10–500 Hz：下限要大於心跳最高頻率 3.33 Hz 的兩倍（取樣定理），
// 上限受 115200 baud 限制（每行約 14 字元，約 0.12 ms/字元 → 最多約 680 行/秒）。
// 不送指令時行為和原本完全一樣；heart_monitor.py 開序列埠後會自動送出。
//
// 搖桿模組（即時調整濾波器）：VRx -> A1、VRy -> A2、SW -> D2、+5V -> 5V、GND -> GND。
// 約每 50 ms 多送一行 J,x,y,sw（x、y 為 0–1023，sw 按下 = 0），heart_monitor.py 用來
// 調高通（X 軸）與低通（Y 軸）截止頻率，按下按鍵回到預設。沒接搖桿也不影響心率資料：
// 不想送搖桿資料就把 JOY_ENABLE 改成 false。

const float FS_DEFAULT = 100.0;
const float FS_MIN = 10.0;
const float FS_MAX = 500.0;

unsigned long sample_us = 10000UL;   // 10 ms -> 100 Hz
unsigned long next_sample;
char cmd[12];

const bool JOY_ENABLE = true;
const int JOY_X_PIN = A1;
const int JOY_Y_PIN = A2;
const int JOY_SW_PIN = 2;
const unsigned long JOY_MS = 50;      // 搖桿每 50 ms 讀一次（20 Hz 就夠手動調整）
unsigned long next_joy = 0;
byte cmd_len = 0;

void set_rate(float fs)
{
  if (fs < FS_MIN) fs = FS_MIN;
  if (fs > FS_MAX) fs = FS_MAX;
  sample_us = (unsigned long)(1000000.0 / fs + 0.5);
  next_sample = micros();            // 從現在開始用新的間隔
}

void read_command()
{
  // 不等待：有字元才讀，讀到換行才解析，不影響取樣時刻
  while (Serial.available() > 0) {
    char c = Serial.read();
    if (c == '\n' || c == '\r') {
      cmd[cmd_len] = '\0';
      if (cmd_len > 1 && (cmd[0] == 'R' || cmd[0] == 'r')) {
        set_rate(atof(cmd + 1));
      }
      cmd_len = 0;
    } else if (cmd_len < sizeof(cmd) - 1) {
      cmd[cmd_len++] = c;
    }
  }
}

void setup()
{
  Serial.begin(115200);
  pinMode(JOY_SW_PIN, INPUT_PULLUP);  // 搖桿按鍵按下時接地 -> 讀到 0
  set_rate(FS_DEFAULT);
}

void loop()
{
  // 等到預定的取樣時刻再往下執行，然後把預定時刻往後推一個取樣間隔。
  while ((long)(micros() - next_sample) < 0) {
    read_command();
  }
  next_sample += sample_us;

  unsigned long sample_time = micros();
  int val = analogRead(A0);
  Serial.print(sample_time);
  Serial.print(',');
  Serial.println(val);

  // 搖桿放在送完心率樣本之後讀，不影響 A0 的取樣時刻。
  // 讀完再「空讀」一次 A0，讓 ADC 多工器切回 A0，下一筆脈搏資料才不會受 A2 電壓影響。
  if (JOY_ENABLE && (long)(millis() - next_joy) >= 0) {
    next_joy = millis() + JOY_MS;
    int jx = analogRead(JOY_X_PIN);
    int jy = analogRead(JOY_Y_PIN);
    int sw = digitalRead(JOY_SW_PIN);
    analogRead(A0);
    Serial.print("J,");
    Serial.print(jx);
    Serial.print(',');
    Serial.print(jy);
    Serial.print(',');
    Serial.println(sw);
  }
}
