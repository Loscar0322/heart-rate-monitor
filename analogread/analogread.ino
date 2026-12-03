// analogread.ino - Arduino 端：讀取紅外光感測器並送出時間戳與 ADC 值
//
// 每行格式：micros,adc，例如 1234560,617。
// micros() 是 Arduino 實際取樣時刻，約每 70 分鐘回捲一次，由 Python 端處理。
//
// 取樣頻率可調整：電腦送一行 "R<Hz>"（例如 R200）就改成該取樣率，預設 100 Hz。
// 範圍 10–500 Hz：下限要大於心跳最高頻率 3.33 Hz 的兩倍（取樣定理），
// 上限受 115200 baud 限制（每行約 14 字元，約 0.12 ms/字元 → 最多約 680 行/秒）。
// 不送指令時行為和原本完全一樣；heart_monitor.py 開序列埠後會自動送出。

const float FS_DEFAULT = 100.0;
const float FS_MIN = 10.0;
const float FS_MAX = 500.0;

unsigned long sample_us = 10000UL;   // 10 ms -> 100 Hz
unsigned long next_sample;
char cmd[12];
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
}
