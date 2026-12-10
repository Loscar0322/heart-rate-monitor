# 紅外光心率監測（信號與系統期末專題）

Arduino UNO 取樣紅外光 PPG 信號，Python 濾波後用波峰間期法與 FFT 算心率，電腦視窗與手機網頁即時顯示。
新加入三個功能：

1. **搖桿即時調整高通／低通截止頻率**，畫面上看得到頻率響應與波形跟著變
2. **雲端儀表板**：部署在 Google Cloud Run，任何地方打開網址都能看即時心率
3. **Gemini AI 分析**：網頁上按一下，Gemini 解說目前的心率、信號品質、濾波器設定，並給一般健康建議

## 功能總覽（對照展示影片 v4）

影片是 `心率監測_demo_字幕版_v4.mp4`（2:31），時間是大約的段落開頭，方便簡報時跳到對應畫面。

| 功能 | 怎麼看到 | 對應要求 | 影片 |
|---|---|---|---|
| 即時原始波形 | 主視窗左上 | 必做 1 | 0:00 |
| 濾波後找出每個心跳、算即時心率（波峰間期法） | 主視窗左中、上方大字 | 必做 2、延伸 (4) | 0:08 |
| 信號品質紅綠燈：手指移動、脈搏太小、兩法不一致時警告，放穩後自動恢復 | 上方燈號與警告文字 | 延伸 (7) | 0:24 |
| 調整取樣率（10–500 Hz），濾波器、陷波頻率跟著重新設計 | 上方「取樣率」下拉、`--fs` | 探究 (A) | 0:44 |
| matplotlib 視窗（同樣六張圖，可互相切換） | 右上按鈕、`--ui mpl` | — | 0:52 |
| 電腦網頁／手機即時儀表板（同一個 WiFi） | 右上角網址 | 延伸 (9)(10) | 1:04 |
| **新**：拖滑桿或推搖桿調高通 HP、低通 LP，FIR 頻率響應與 z 平面零點即時更新 | 心率下方滑桿、搖桿、方向鍵 | 延伸 (4)(5) 加強 | 1:23 |
| **新**：HP 調太高切到心跳頻帶 → 波峰法數到諧波、和 FFT 不一致，立刻亮紅燈 | 品質燈變紅 | 延伸 (7) 示範 | 1:35 |
| **新**：一鍵回預設 0.67–3.33 Hz（40–200 BPM） | 「預設 0.67–3.33 Hz」按鈕、按下搖桿、Home 鍵 | — | 1:43 |
| **新**：Cloud Run 雲端儀表板，手機開網址就能看，不用同一個 WiFi | `--cloud 網址 --cloud-token 密碼` | 延伸 (9) 加強 | 1:52 |
| **新**：Gemini AI 解讀心率、濾波設定與 HRV，Gemini 小助手用泡泡說重點 | 網頁「請 Gemini 分析」或點小助手 | 新增 | 1:56 |
| CSV 自動記錄（時間戳＋原始 ADC） | 上方顯示檔名 | 延伸 (1) | 2:03 |
| 離線分析錄好的資料，兩種心率算法互相比對 | `--analyze offline --files 檔名.csv` | 延伸 (2)(5)、探究 (E) | 2:16 |
| 即時頻譜、FIR 頻率響應、z 平面零點圖 | 主視窗右側 | 延伸 (3)(4)(5) | 全程可見 |
| 探究題 (A)–(D)：降取樣率、燈光混疊、降 ADC 位元、按壓力道 | `--analyze rate / lamp / bits / pressure` | 探究 (A)–(D) | 影片未錄 |

```
heart_monitor.py        電腦端主程式（全部功能）
analogread/analogread.ino  Arduino 端（心率 A0 ＋ 搖桿 A1/A2/D2，可調取樣率）
dashboard.html          網頁儀表板（電腦端的手機網頁與雲端共用）
gemini_ai.py            呼叫 Gemini API（只用標準函式庫）
cloud/app.py            雲端伺服器（Flask，Cloud Run）
Dockerfile              Cloud Run 建置用
```

## 安裝與執行

```
pip install -r requirements.txt
python heart_monitor.py            # 自動找 Arduino，開 Tkinter 主視窗
python heart_monitor.py COM4       # 指定埠號
python heart_monitor.py --demo     # 沒有 Arduino 時用模擬信號
```

Arduino 端用 Arduino IDE 上傳 `analogread/analogread.ino`。

## 新功能 1：搖桿調整高通／低通

![搖桿調濾波器](docs/demo_joystick_filter.png)

上圖是把高通調到 1.06 Hz 的效果：基頻（72 BPM = 1.2 Hz）被削弱、第二諧波（2.4 Hz）留下來，
波峰法數到兩倍的心跳（144 BPM），和 FFT 的 72 BPM 不一致，品質燈變紅。按搖桿回到預設就恢復。

**接線**（常見的雙軸搖桿模組，5 支腳）：

| 搖桿模組 | Arduino UNO |
|---|---|
| GND | GND |
| +5V | 5V |
| VRx | A1 |
| VRy | A2 |
| SW | D2 |

感測器照舊接 A0。腳位寫在 `analogread.ino` 開頭（`JOY_X_PIN` 等），接不同腳改那裡就好。

**操作**：

| 動作 | 效果 |
|---|---|
| X 軸往右／左 | 高通截止頻率升高／降低（0.10–2.00 Hz） |
| Y 軸往上／下 | 低通截止頻率升高／降低（1.0–20 Hz，且不超過 0.45·fs） |
| 按下搖桿，或按視窗上的「預設 0.67–3.33 Hz」按鈕 | 回到預設 0.67–3.33 Hz（40–200 BPM） |
| 沒有搖桿時 | 視窗上的 HP / LP 滑桿，或鍵盤 ← → 調高通、↑ ↓ 調低通、Home 回預設 |

- 搖桿放開會彈回中間，所以用「推多遠＝改多快」：推到底每秒變 2 倍（對數刻度，低頻也能調得細），放開就停在目前的值。
- 方向相反時，把 `heart_monitor.py` 開頭的 `JOY_INVERT_X` / `JOY_INVERT_Y` 改成 `True`。
- 每次改截止頻率就重新用 `firwin` 設計 FIR（長度仍是 2 秒），畫面上會更新：
  頻率響應曲線與綠色截止虛線、頻譜上的綠色截止虛線、濾波後波形與標題、上方文字與手機網頁，
  以及 **z 平面零點圖（右下兩張）**：左邊是陷波器（紅圈，20 Hz），右邊是帶通 FIR 的零點（藍圈）。
  帶通那張畫 z = 1 附近的上半圓（通帶在 100 Hz 時只佔 2–12°），綠線是截止角度 ω = 2π·f/fs，
  通帶那段圓弧（綠色粗線）上沒有零點，調 HP / LP 時這段空隙跟著移動，放大範圍也自動跟著低通調整。
- Arduino 每 50 ms 多送一行 `J,x,y,sw`，心率資料格式 `micros,adc` 不變，CSV 也不變。
  讀完搖桿會再空讀一次 A0，讓 ADC 切回感測器通道，不影響下一筆脈搏資料。

**可以拿來展示的現象**（簡報用）：

- 高通太高（> 心跳基頻）：基頻被濾掉、只剩諧波，波峰法心率變兩倍。
- 低通太低（< 心跳基頻）：波形幾乎消失，品質燈顯示脈搏太小。
- 低通拉高到 10 Hz 以上：重搏波、雜訊都留下來，波形變毛、可能多抓波峰；20 Hz 燈光仍被陷波器擋掉。
- 高通降到 0.1 Hz：呼吸造成的基線起伏進來，波形上下飄。

## 新功能 2：雲端儀表板（Google Cloud Run）

```
電腦 heart_monitor.py --cloud 網址 ──每秒上傳──▶ Cloud Run（cloud/app.py）◀── 任何人的手機／電腦瀏覽器
                                                     │
                                                     └──▶ Gemini API（網頁按「請 Gemini 分析」）
```

雲端只收電腦算好的結果（和手機網頁同一份資料），不需要 numpy／scipy，映像檔很小。

### 部署步驟（第一次，約 10 分鐘）

1. 到 [Google AI Studio](https://aistudio.google.com/apikey) 建立 **Gemini API 金鑰**。
2. 到 [Google Cloud Console](https://console.cloud.google.com/) 建一個專案，並啟用帳單（Cloud Run 有每月免費額度，課堂展示用不太會超過，但一定要綁卡）。
3. 自己想一個**上傳密碼**（例如一串隨機英數字），等一下雲端和電腦端都要填一樣的。
4. 二擇一部署：

**方法 A：網頁主控台，直接連 GitHub（不用裝任何東西）**

1. Cloud Run →「部署容器」→「服務」→ 選「**從存放區持續部署（GitHub）**」→「設定 Cloud Build」。
2. 連結 GitHub、選這個 repo、分支 `^main$`、建構類型選 **Dockerfile**（路徑 `/Dockerfile`）。
3. 服務名稱 `heart-monitor`、區域 `asia-east1（台灣）`、驗證選「**允許未經驗證的叫用**」（網頁才能公開看）。
4. 展開「容器、磁碟區、網路、安全性」：
   - 「設定」→ 要求逾時 `3600` 秒；「修訂版本調度」→ 執行個體數上限 `1`
   - 「變數與密鑰」→ 新增環境變數 `UPLOAD_TOKEN` = 你的上傳密碼、`GEMINI_API_KEY` = 你的金鑰
5. 按「建立」。之後每次 push 到 main 都會自動重新部署。

**方法 B：指令（裝了 [gcloud CLI](https://cloud.google.com/sdk/docs/install) 或用 Cloud Shell）**

```
gcloud auth login
gcloud config set project 你的專案ID
gcloud services enable run.googleapis.com cloudbuild.googleapis.com artifactregistry.googleapis.com
gcloud run deploy heart-monitor --source . --region asia-east1 --allow-unauthenticated ^
  --max-instances 1 --timeout 3600 ^
  --set-env-vars UPLOAD_TOKEN=你的上傳密碼,GEMINI_API_KEY=你的金鑰
```

（PowerShell 換行符號用反引號 `` ` ``，上面是 cmd 的 `^`；也可以全部打在同一行。）
想更安全可以把金鑰放 Secret Manager，改用 `--set-secrets GEMINI_API_KEY=gemini-api-key:latest`。

部署完會得到網址，像 `https://heart-monitor-xxxxx.asia-east1.run.app`。打開 `網址/healthz` 看到 `"ai": true` 代表金鑰設定成功。

### 電腦端連到雲端

```
python heart_monitor.py --cloud https://heart-monitor-xxxxx.asia-east1.run.app --cloud-token 你的上傳密碼
```

或先設環境變數，之後直接 `python heart_monitor.py` 就會上傳：

```
$env:HM_CLOUD_URL = "https://heart-monitor-xxxxx.asia-east1.run.app"
$env:HM_CLOUD_TOKEN = "你的上傳密碼"
```

視窗搖桿那一列後面會顯示「雲端：同步中」。任何人用手機打開雲端網址就能看，不用同一個 WiFi。

**注意**：

- 資料只放在雲端的記憶體：沒人用時 Cloud Run 會休眠（下次打開要等幾秒），休眠後資料清空，電腦端繼續上傳就恢復。
- 執行個體上限設 1，所有人才會看到同一份資料。
- 電腦停止上傳超過 5 秒，網頁會顯示「量測電腦已離線」。
- 開著網頁時 Cloud Run 會一直計費用時間（SSE 長連線），展示完把分頁關掉；免費額度約每月 50 小時 vCPU。

## 網頁桌寵：Gemini 擬人小助手

雲端與電腦端的網頁右下角有一隻 Gemini 擬人小助手（藍紫漸層的四角星，旁邊有小閃光），牠就是 Gemini 的化身：

- **點牠就會真的問 Gemini**（和下方「Gemini AI 分析」同一個功能），用對話泡泡說出回答的重點，完整內容放在下方卡片；
  一分鐘內再點會說心率和信號處理小知識（保護免費額度）。沒設定 `GEMINI_API_KEY` 時牠會提醒你。
- 跳動速度＝你目前的心率（每拍 60/BPM 秒）
- 心率 > 100 變橘紅、冒汗、發抖；< 55 變暗、閉眼想睡；信號不好時頭上出現「?」；量測電腦離線就睡覺
- 可以拖曳（手機也行），位置會記住；滑鼠移上去按 × 收起，右下角按「叫出 Gemini 小助手」再叫回來

## 新功能 3：Gemini AI 分析

網頁（雲端或電腦端的手機網頁都有）最下面「Gemini AI 分析」：

- 按「請 Gemini 分析目前數據」：把目前心率、兩種方法的結果、警告、取樣率、**高通／低通設定**、
  最近 60 秒每拍心率的平均／最大／最小／標準差、RMSSD（心率變異），雲端還有最近 30 分鐘的趨勢，送給 Gemini。
- Gemini 用繁體中文回答：信號品質解讀、濾波器設定合不合適與怎麼調、心率的一般性解讀與生活建議。
- 上面的輸入框可以加問題，例如「為什麼波峰法和 FFT 不一樣？」。
- 送出的只有數字摘要，不送原始波形；15 秒內重複按會回上一次的結果（保護免費額度）。
- 預設模型 `gemini-3.6-flash`，失敗時自動改用 `gemini-3.5-flash-lite`；要換模型設環境變數 `GEMINI_MODEL`。
- 只在電腦端用（不上雲）也可以：先 `$env:GEMINI_API_KEY = "你的金鑰"` 再執行 `heart_monitor.py`，手機網頁就有 AI。

**金鑰不要寫進程式或 commit 進 GitHub**，只放在環境變數或 Cloud Run 設定裡（`.gitignore` 已排除 `.env`）。
AI 回答僅供課堂練習參考，不是醫療診斷。

## 主視窗（Tkinter，預設）同時有的功能


![主視窗](docs/demo_gui.png)

| 位置 | 內容 | 對應要求 |
|---|---|---|
| 左上 | 原始波形（即時） | 必做 1 |
| 左中 | 濾波後波形＋每個心跳標記 | 必做 2、延伸 (4) |
| 上方大字 | 心率 BPM（最近 8 拍中位數）、紅綠燈品質指示、警告原因 | 必做 2、延伸 (7) |
| 左下 | 每拍更新的心率趨勢 | 延伸 (6) |
| 右上 | 即時頻譜（標出心跳頻帶與 20 Hz 燈光混疊） | 延伸 (3) |
| 右中 | FIR 頻率響應 | 延伸 (4) |
| 右下 | z 平面零點圖兩張：陷波（零點在單位圓上 72° = 20 Hz）、帶通（跟著 HP/LP 變） | 延伸 (5) |
| 背景 | 自動記錄 CSV（上方顯示檔名） | 延伸 (1) |
| 背景 | 手機網頁伺服器，右上角顯示網址，手機連同一個 WiFi 打開即可 | 延伸 (9)(10) |
| 心率下方 | **高通 / 低通滑桿＋目前截止頻率**，Arduino 搖桿、滑桿、方向鍵都能調 | 新增 |
| 背景（加 `--cloud`） | 每秒上傳到 Google Cloud Run 雲端儀表板，網頁上可請 Gemini AI 分析 | 新增 |
| 右上按鈕 | 「切換到 matplotlib 視窗」 | — |

離線分析與探究題 (A)–(D) 不放在主視窗，錄好 CSV 後用指令跑（見下方「離線分析與探究題」）。

**為什麼不卡**：波形圖的橫軸固定是「相對現在 −5～0 秒」，頻譜以最大值為 0 dB，所以座標軸幾乎不用變；每次更新只重畫會動的線（matplotlib blit），頻率響應、z 平面這些不會變的圖不重畫。一次更新約 10 ms，只有縱軸範圍需要改時才整張重畫。

## 切換成 matplotlib 視窗

按主視窗右上角的按鈕，或直接執行：

```
python heart_monitor.py --ui mpl
```

matplotlib 視窗有同樣六張圖與心率，CSV、手機網頁、搖桿、雲端上傳也同時進行（沒有滑桿，用方向鍵）；下方有「Analyze this CSV」（離線分析這次的記錄）和「Switch to Tk GUI」（切回主視窗）兩個按鈕。

## 其他選項

```
python heart_monitor.py --no-web             不開手機網頁
python heart_monitor.py --no-csv             不記錄 CSV
python heart_monitor.py --csv lamp.csv       指定 CSV 檔名（錄探究題資料時方便）
python heart_monitor.py --web-port 8000      手機網頁換埠號
python heart_monitor.py --cloud 網址 --cloud-token 密碼   同步上傳到雲端儀表板（見上方）
python heart_monitor.py --ui basic           必做版簡易視窗（只有原始＋濾波波形和心率）
```

## 離線分析與探究題

```
python heart_monitor.py --analyze offline  --files record.csv     延伸 (2)(5)、探究 (E)：兩法比較、零點圖、時間戳抖動
python heart_monitor.py --analyze rate     --files record.csv     探究 (A)：降低取樣率
python heart_monitor.py --analyze lamp     --files lamp.csv       探究 (B)：燈光混疊
python heart_monitor.py --analyze bits     --files record.csv     探究 (C)：降低 ADC 位元數
python heart_monitor.py --analyze pressure --files light.csv medium.csv heavy.csv   探究 (D)
python heart_monitor.py --analyze offline  --demo                 沒有檔案時用模擬資料試跑
```

結果文字印在終端機，圖存到 `analysis_offline/` 或 `explore_<名稱>/` 資料夾。

**手機網頁注意**：Windows 第一次執行時防火牆會詢問，要允許「私人網路」；手機和電腦要在同一個 WiFi（學校網路擋的話改用手機熱點）。沒裝 flask 也能執行，只是手機網頁會關閉。

## 判定門檻（已放寬，集中在程式開頭）

| 參數 | 現在 | Lesson 9 | 意義 |
|---|---|---|---|
| `IBI_CV_MAX` | 25% | 10% | IBI 變異超過才判漏抓或多抓 |
| `PEAK_FFT_BINS` | 2 格（10 秒窗 = 12 BPM） | 1 格 | 波峰法與 FFT 法差距超過才判 NG |
| `BEAT_DEV_MAX` | 40% | — | 新一拍偏離最近幾拍多少才當誤抓 |
| `PEAK_RATIO_MIN` | 1.1 | — | 頻譜主峰 / 次峰的最低比值 |
| `MOTION_ADC` | 60 | — | 0.2 秒內跳多少 ADC 才算手指移動 |
| `ERR_BPM_MAX` | 5 BPM | — | 探究 (A)(C) 和參考值差多少以內算 OK |

## 探究題錄資料的方法

邊量邊錄就好（預設就會存 CSV），每段至少 30 秒，按「停止」存檔後用上面的 `--analyze` 指令分析。

- (A)(C)：正常量一段 60 秒。(A) 每 k 點取 1 點，等同把 Arduino 取樣變慢。
- (B)：不放手指，感測器對著日光燈或 LED 燈錄 20 秒。台灣 60 Hz 電網，燈光閃爍 120 Hz，預測混疊到 20 Hz。
- (D)：輕、中、重各錄一段（可用 `--csv light.csv` 指定檔名），分析時 `--files` 一次給三個檔。

## 簡報可以講的重點

- 和 Lab 8/9 的差別：取樣率由 Arduino 時間戳算出，濾波器也依這個值設計；IBI 用時間戳相減。
- filtfilt 是零相位，波峰不會延遲；但要超過 3 倍濾波器長度的資料（約 6 秒），所以開頭先顯示收集中。
- 10 秒一窗的 FFT 解析度只有 6 BPM，FFT 心率只會出現 72、78、84 這種 6 的倍數。
- 心率會隨呼吸一拍一拍變動（呼吸性竇性心律不整），所以即時心率取最近 8 拍中位數。
- 手指移動會讓原始值階梯式跳動，濾波器遇到階梯會振鈴產生假波峰，所以要偵測移動並暫停更新。
- (5) 陷波器 h = [1, −2cos ω0, 1]，兩個零點 e^{±jω0} 在單位圓上，ω0 = 2π·20/100 = 72°，該頻率增益為 0；圓上 0° 是 0 Hz，180° 是 50 Hz（Nyquist）。
- (A) 平均心率到接近 2 × f_HR 都算得出來，但每拍時間只能落在 1/fs 的格子上，IBI 變異變大；低於 2 × f_HR 就混疊成錯的心率。
- (C) 脈搏起伏只有約 10 個 ADC，量化間隔接近這個值（約 7 位元以下）脈搏就被淹沒。
- (D) 太輕信號小、太重把血液壓走，中等力道的 AC/DC 最大。
- 架構：讀序列埠、分析、視窗、手機網頁各在不同執行緒，所以能同時進行而不互相卡住。


