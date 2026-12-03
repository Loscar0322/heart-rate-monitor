# -*- coding: utf-8 -*-
"""紅外光心率監測：期末專題整合版（必做＋全部延伸挑戰＋全部延伸探究題，所有功能同時運作）。

Arduino 端上傳 analogread.ino（每行 micros,adc，預設 100 Hz）。
取樣頻率可調整（--fs 或 Tk 視窗上方的「取樣率」）：開序列埠後送 "R<Hz>" 給 Arduino，
濾波器長度、陷波頻率（燈光混疊）、緩衝長度、移動偵測、頻譜等都依取樣率重新計算；
實際取樣率仍以時間戳量出的值為準（舊版 .ino 不認得指令時，會照舊 100 Hz 並跳出提示）。
前處理沿用 Lesson 8/9：detrend → 0.67–3.33 Hz 帶通 FIR（201 點）→ filtfilt 零相位，
波峰間期法與 FFT 主峰法交叉驗證；取樣率一律由 Arduino 時間戳量出。

執行後預設開啟 Tkinter 主視窗（延伸 8），以下功能同時進行：
  - 即時原始波形、濾波前後波形與心跳標記（必做、延伸 4）
  - 心率 BPM：每拍更新、最近 8 拍中位數、趨勢圖（必做、延伸 6）
  - 即時頻譜（延伸 3）、FIR 頻率響應（延伸 4）、z 平面零點圖（延伸 5）
  - 信號品質紅綠燈與警告原因（延伸 7）
  - 自動記錄 CSV（延伸 1）
  - 背景網頁伺服器，手機連同一個 WiFi 打開視窗上顯示的網址即可觀看（延伸 9、10）
  - 搖桿即時調整濾波器：X 軸（A1）調高通、Y 軸（A2）調低通、按下（D2）回預設；
    沒有搖桿時用視窗上的滑桿或方向鍵 ← → ↑ ↓。頻率響應、頻譜上的截止線、濾波後波形跟著變
  - --cloud：資料上傳到 Google Cloud Run 上的雲端儀表板（cloud/app.py），任何地方都能看
  - Gemini AI：網頁上按「請 Gemini 分析」，把心率摘要送給 Gemini 解說（需要 GEMINI_API_KEY）
  - 離線分析（延伸 2、5、探究 E）與探究題 (A)–(D) 用 --analyze 執行（見下方用法）
視窗右上角可切換成 matplotlib 視窗（同樣的圖與功能），matplotlib 視窗下方也能切回來。

用法：
    python heart_monitor.py                  Tkinter 主視窗，自動找 Arduino
    python heart_monitor.py COM4             指定埠號
    python heart_monitor.py --demo           沒有 Arduino 時用模擬信號
    python heart_monitor.py --ui mpl         改用 matplotlib 視窗
    python heart_monitor.py --ui basic       必做版簡易視窗
    python heart_monitor.py --fs 200         取樣頻率改成 200 Hz（Tk 視窗上方也能選）
    python heart_monitor.py --no-web --no-csv
    python heart_monitor.py --cloud https://xxx.a.run.app --cloud-token 密碼   同步上傳到雲端儀表板
    python heart_monitor.py --analyze offline --files record.csv   不開視窗直接分析
    python heart_monitor.py --analyze rate --files record.csv      (A) 取樣率降到多少心率開始出錯
    python heart_monitor.py --analyze rate --demo --rates 10 8 6 5 4 3 2 --antialias
    python heart_monitor.py --analyze bits --files record.csv      (C) 只保留高 N 位元，心率何時出錯
    python heart_monitor.py --analyze timestamp --files record.csv (E) Arduino 與電腦時間戳穩定度

需要的套件：pip install pyserial numpy scipy matplotlib flask（沒有 flask 時只是關閉手機網頁）
所有量測僅作信號處理練習，不做醫療判讀。
"""
import argparse
import csv
import datetime
import json
import os
import socket
import sys
import threading
import time
from collections import deque

import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import detrend, filtfilt, find_peaks, firwin, freqz

# ============================================================================
# 參數與判定門檻（全部集中在這裡，依自己的感測器調整）
# ============================================================================
FS_NOMINAL = 100.0       # Arduino 標稱（設定）取樣率；用 set_sample_rate() / --fs 改，實際值由時間戳量出
FS_MIN, FS_MAX = 10.0, 500.0     # 可設定範圍：下限要 > 2×3.33 Hz（取樣定理），上限受 115200 baud 限制
FS_CHOICES = (25, 50, 100, 200, 250, 500)   # Tk 視窗下拉選單的選項（也可以自己打數字）
WIN_SEC = 5.0            # 波形畫面顯示幾秒
BUF_SEC = 10.0           # 濾波、頻譜、心率計算用的資料長度（Lesson 9 的 10 秒一窗）
MAXLEN = int(FS_NOMINAL * BUF_SEC)
BPM_MIN, BPM_MAX = 40.0, 200.0   # 心跳頻帶 40–200 BPM = 0.67–3.33 Hz（Lesson 8）
FIR_SEC = 2.0            # 帶通 FIR 長度固定為 2 秒：100 Hz 時 = 201 點（Lesson 8），換取樣率頻寬不變
NUMTAPS = 201            # 100 Hz 時的帶通 FIR 長度（Lesson 8）；其他取樣率用 numtaps_for(fs)
BAND = (BPM_MIN / 60, BPM_MAX / 60)
LAMP_HZ = 120.0          # 室內燈光閃爍頻率（60 Hz 電網的兩倍）
NOTCH_HZ = 20.0          # 120 Hz 燈光在 100 Hz 取樣下混疊到 |120-100| = 20 Hz；其他取樣率用 lamp_alias(fs)
TREND_SEC = 60.0         # 心率趨勢圖顯示幾秒

# 以下是「誤差容許」門檻，已比 Lesson 9 的標準放寬，避免實際量測時警告一直跳
IBI_CV_MAX = 0.25        # IBI 標準差 / 平均超過 25% 才算漏抓或多抓（Lesson 9 用 10%）
PEAK_FFT_BINS = 2.0      # 波峰法與 FFT 法差距超過幾個 FFT 頻率格才判 NG（10 秒一窗 1 格 = 6 BPM；Lesson 9 用 1 格）
BEAT_DEV_MAX = 0.40      # 新一拍的 BPM 偏離最近幾拍中位數超過 40% 才視為誤抓
PEAK_RATIO_MIN = 1.1     # 頻譜主峰 / 次峰低於這個值，表示主峰不夠突出
MOTION_ADC = 60          # 0.2 秒內原始 ADC 變化超過這個值，視為手指移動或壓力改變
MIN_PULSE_ADC = 3.0      # 濾波後脈搏峰對峰值小於幾個 ADC，只是量化雜訊、不是脈搏
HR_AVG_BEATS = 8         # 畫面上的心率取最近幾拍的中位數
ERR_BPM_MAX = 5.0        # 探究題 (A)(C)：和參考值差幾 BPM 以內算 OK

# 搖桿即時調整濾波器（Arduino A1 = X 軸 → 高通、A2 = Y 軸 → 低通、D2 = 按鍵 → 回到預設）
# 搖桿放開會彈回中間，所以用「推多遠 = 改多快」：推到底每秒變 2 倍（對數刻度，低頻也調得細）
HP_RANGE = (0.10, 2.00)  # 高通截止頻率可調範圍 Hz（預設 BAND[0] = 0.67 Hz = 40 BPM）
LP_RANGE = (1.00, 20.0)  # 低通截止頻率可調範圍 Hz（預設 BAND[1] = 3.33 Hz = 200 BPM），另外不超過 0.45·fs
CUT_GAP = 0.3            # 低通至少要比高通高多少 Hz
JOY_CENTER = 512         # 搖桿中間的 ADC 值
JOY_DEAD = 70            # 中間附近 ±70 不動作（搖桿回中時不會剛好 512）
JOY_OCT_PER_SEC = 1.0    # 推到底時每秒變幾個八度（1 = 每秒 ×2）
JOY_INVERT_X = False     # 方向相反時改成 True
JOY_INVERT_Y = False
KEY_STEP = 2 ** (1 / 6)  # 鍵盤方向鍵（沒有搖桿時）每按一下 ×1.12（1/6 個八度）


# ============================================================================
# 共用：序列埠、模擬信號、Lesson 8/9 前處理與波峰間期法（必做）
# ============================================================================


def find_port():
    """列出所有序列埠，優先回傳說明裡像 Arduino 或 USB 轉序列的那一個。"""
    from serial.tools import list_ports

    ports = list(list_ports.comports())
    if not ports:
        sys.exit("找不到序列埠；請檢查 Arduino 的 USB 線是否接好。")
    # Windows 上常有主機板內建的 COM1；優先選說明裡像 Arduino 或 USB 轉序列的埠
    keywords = ("arduino", "ch340", "ch910", "usb")
    arduino_like = [p for p in ports
                    if any(k in (p.description or "").lower() for k in keywords)]
    port = (arduino_like or ports)[0].device
    print("可用的序列埠：" + "、".join(f"{p.device}（{p.description}）" for p in ports))
    print(f"自動選用序列埠：{port}；選錯時請在指令後面加上埠號，例如 COM4")
    return port


def serial_source(port, fs=None, on_joy=None):
    """讀取 Arduino 的 ``micros,adc`` 資料，產生 (秒, ADC, 原始 micros, 電腦收到的時間)；
    暫時沒有資料時產生 None。fs 給定時先送 "R<Hz>" 要 Arduino 改取樣率。
    搖桿資料行 ``J,x,y,sw``（新版 analogread.ino 約每 50 ms 一行）交給 on_joy(x, y, sw)，不進心率資料。"""
    import serial

    fs = fs or FS_NOMINAL
    ser = serial.Serial(port, 115200, timeout=0.2)
    # 開啟序列埠會讓 Arduino 重新啟動，micros() 從 0 開始計時。
    # 等它開機完成，送出取樣率指令，再清掉殘留的資料與第一行可能不完整的資料。
    time.sleep(2.0)
    ser.write(f"R{fs:g}\n".encode("ascii"))
    ser.flush()
    time.sleep(0.1)
    ser.reset_input_buffer()
    ser.readline()
    print(f"已要求 Arduino 以 {fs:g} Hz 取樣（實際取樣率由時間戳確認）")
    previous_tick = None
    elapsed = 0.0
    dropped = 0
    try:
        while True:
            raw = ser.readline().decode("ascii", errors="ignore").strip()
            pc_time = time.perf_counter()
            if not raw:
                yield None        # 暫時沒有資料：讓主迴圈去更新畫面，視窗才不會沒有回應
                continue
            if raw[0] in "Jj":
                try:
                    parts = [int(v) for v in raw.split(",")[1:]]
                    if on_joy and len(parts) >= 2:
                        on_joy(parts[0], parts[1], parts[2] if len(parts) > 2 else 1)
                except ValueError:
                    pass
                continue
            try:
                tick_text, adc_text = raw.split(",")
                tick = int(tick_text)
                adc = int(adc_text)
                if not 0 <= adc <= 1023:
                    raise ValueError("ADC out of range")
            except ValueError:
                dropped += 1
                if dropped % 50 == 1:
                    print(f"[warn] 已丟棄 {dropped} 行無法解析的資料：{raw!r}")
                continue
            if previous_tick is not None:
                # 以 2**32 取餘數求相鄰時間差，micros() 回捲時差值仍然正確。
                dt_us = (tick - previous_tick) % 2**32
                if 0 < dt_us < 1_000_000:
                    elapsed += dt_us / 1e6
                else:
                    # 時間差為 0 或超過 1 秒：Arduino 重新啟動或資料錯誤，
                    # 以標稱取樣間隔接續，不讓時間軸跳躍。
                    print(f"[warn] 時間戳不連續（{previous_tick} -> {tick}），以 "
                          f"{1/FS_NOMINAL:.3f} s 接續")
                    elapsed += 1.0 / FS_NOMINAL
            previous_tick = tick
            yield elapsed, adc, tick, pc_time
    finally:
        ser.close()


def demo_source(bpm=72.0, realtime=True, seed=0, fs=None):
    """模擬 Arduino：fs Hz（預設為設定的取樣率）、直流約 600、脈搏起伏約 1%、緩慢漂移、雜訊，
    以及 120 Hz 燈光干擾（直接用 120 Hz 取樣，所以 100 Hz 時自然混疊成 20 Hz）。
    產生的格式與 serial_source() 相同，方便沒有硬體時測試。"""
    fs = fs or FS_NOMINAL
    rng = np.random.default_rng(seed)
    n = 0
    t0 = time.perf_counter()
    f_hr = bpm / 60.0
    while True:
        t = n / fs
        tick = int(t * 1e6 + rng.normal(0, 8)) % 2**32      # 時間戳帶一點抖動
        phase = 2 * np.pi * f_hr * t + 0.05 * np.sin(2 * np.pi * 0.25 * t)
        pulse = np.sin(phase) + 0.4 * np.sin(2 * phase - 0.8)  # 主波＋重搏波的形狀
        y = (600 + 6 * pulse + 15 * np.sin(2 * np.pi * 0.08 * t)
             + 1.5 * np.sin(2 * np.pi * LAMP_HZ * t) + rng.normal(0, 1.0))
        adc = int(np.clip(round(y), 0, 1023))
        if realtime and t0 + t - time.perf_counter() > 0.05:
            yield None            # 還沒到這一筆的時間：模擬「暫時沒有資料」
            continue
        yield t, adc, tick, time.perf_counter()
        n += 1


def design_bandpass(fs, numtaps=None, band=None):
    """Lesson 8：0.67–3.33 Hz（40–200 BPM）帶通 FIR，長度 2 秒（100 Hz 時 201 點）。
    fs 用 Arduino 時間戳量出來的值，不直接寫死 100 Hz。
    band = (高通, 低通) 截止頻率；省略時用 BAND（搖桿可即時改，見 clamp_band）。"""
    hp, lp = clamp_band(band or BAND, fs)
    return firwin(numtaps or numtaps_for(fs), [hp, lp], fs=fs, pass_zero=False)


def clamp_band(band, fs):
    """把 (高通, 低通) 限制在可調範圍內，低通不超過 0.45·fs，且低通 > 高通 + CUT_GAP。"""
    hp = float(min(max(band[0], HP_RANGE[0]), HP_RANGE[1]))
    lp_max = min(LP_RANGE[1], 0.45 * fs)
    lp = float(min(max(band[1], LP_RANGE[0], hp + CUT_GAP), lp_max))
    if lp < hp + CUT_GAP:                       # 取樣率很低時，讓高通讓步
        hp = max(HP_RANGE[0], lp - CUT_GAP)
    return hp, lp


def preprocess(y, fs, b=None):
    """Lesson 8/9 的前處理：先 detrend 移除直流與線性漂移，再用 filtfilt 做零相位帶通
    （正反各濾一次，不造成時間位移，波峰位置不會被延遲）。
    filtfilt 需要資料長度超過 3 倍濾波器長度，資料不夠時回傳 None。"""
    if b is None:
        b = design_bandpass(fs)
    if len(y) <= 3 * len(b):
        return None
    return filtfilt(b, 1.0, detrend(y))


def detect_beats(z, fs):
    """Lesson 9 的波峰間期法：distance 取 200 BPM 的最短心跳間隔，
    prominence 取 0.35 倍標準差（用相對量，換手指、換壓力也適用）。"""
    peaks, _ = find_peaks(z, distance=int(fs * 60 / BPM_MAX),
                          prominence=0.35 * np.std(z))
    return peaks


def bpm_from_peaks(t_peaks):
    """IBI = 相鄰波峰的時間差（用 Arduino 時間戳，不是索引 / 名目取樣率），
    BPM = 60 / mean(IBI)。波峰不足兩個時回傳 (None, 空陣列)。"""
    if len(t_peaks) < 2:
        return None, np.array([])
    ibi = np.diff(t_peaks)
    return 60.0 / ibi.mean(), ibi


def measured_fs(t):
    """由 Arduino 時間戳算出實際取樣率。"""
    if len(t) < 2 or t[-1] <= t[0]:
        return FS_NOMINAL
    return (len(t) - 1) / (t[-1] - t[0])


def set_sample_rate(fs):
    """設定標稱取樣率（之後開的量測、緩衝長度、模擬信號都用這個值），回傳限制範圍後的值。"""
    global FS_NOMINAL, MAXLEN
    fs = float(min(max(fs, FS_MIN), FS_MAX))
    FS_NOMINAL = fs
    MAXLEN = int(fs * BUF_SEC)
    return fs


def numtaps_for(fs):
    """帶通 FIR 長度 = FIR_SEC 秒的樣本數（奇數）。點數固定的話，取樣率加倍時濾波器時間長度
    減半、過渡帶變兩倍寬；取樣率減半時 filtfilt 需要的 3 倍長度會超過 10 秒緩衝而永遠算不出來。"""
    return int(round(FIR_SEC * fs)) | 1


def lamp_alias(fs, f0=LAMP_HZ):
    """燈光閃爍 f0 被取樣後的混疊頻率 |f0 − k·fs|（k 取最接近的整數），落在 0 ~ fs/2。
    例：100 Hz → 20 Hz、200 Hz → 80 Hz、50 Hz → 20 Hz、250 Hz 以上 → 不混疊（120 Hz）。"""
    return abs(f0 - round(f0 / fs) * fs)


def notch_freqs(fs):
    """即時畫面要抑制的頻率：燈光混疊頻率。太接近心跳頻帶（< 6.7 Hz，帶通上限的 2 倍）就不放陷波器，
    否則零點會把脈搏一起削掉；這種取樣率下燈光干擾本來就落在帶通的通帶附近，只能靠遮光。"""
    f0 = lamp_alias(fs)
    return [f0] if f0 >= 2 * BAND[1] else []




def basic_main(args):
    """必做版：原始波形＋濾波波形，標題顯示心率。"""
    source = demo_source() if args.demo else serial_source(args.port or find_port())
    fs_warned = False
    ts = deque(maxlen=int(FS_MAX * BUF_SEC * 1.1))   # 以最高取樣率配置，分析時只取最近 BUF_SEC 秒
    ys = deque(maxlen=int(FS_MAX * BUF_SEC * 1.1))

    fig, (ax_raw, ax_f) = plt.subplots(2, 1, figsize=(9, 6), sharex=True)
    line_raw, = ax_raw.plot([], [], "b-", lw=1.0)
    ax_raw.set_ylabel("ADC value")
    ax_raw.set_title("Raw signal")
    ax_raw.grid(True)
    line_f, = ax_f.plot([], [], "g-", lw=1.2)
    dots, = ax_f.plot([], [], "ro", ms=5)
    ax_f.set_xlabel("t [s]")
    ax_f.set_ylabel("band-passed")
    ax_f.grid(True)
    title = fig.suptitle("Heart rate: -- BPM", fontsize=14)
    fig.tight_layout()
    plt.show(block=False)

    print("plotting data...（關閉視窗或按 Ctrl-C 結束）")
    last_print = 0.0
    b, b_fs = None, None
    try:
        while plt.fignum_exists(fig.number):
            for _ in range(10):
                sample = next(source)
                if sample is None:
                    break
                ts.append(sample[0])
                ys.append(sample[1])

            if len(ts) > 1:
                t = np.fromiter(ts, float)
                y = np.fromiter(ys, float)
                keep = t >= t[-1] - BUF_SEC
                t, y = t[keep], y[keep]
                fs = measured_fs(t)                 # 取樣率由 Arduino 時間戳確認
                if b_fs is None or abs(fs - b_fs) > max(0.5, 0.01 * fs):
                    b, b_fs = design_bandpass(fs), fs   # 取樣率變了才重新設計濾波器
                if not fs_warned and t[-1] - t[0] > 3:
                    fs_warned = check_rate(fs)
                z = preprocess(y, fs, b)
                ready = z is not None
                if not ready:                        # 資料還不到 filtfilt 需要的長度
                    z, peaks, bpm, ibi = np.zeros_like(y), np.array([], int), None, []
                else:
                    peaks = detect_beats(z, fs)
                    bpm, ibi = bpm_from_peaks(t[peaks])
                yf = z

                t_left = max(t[0], t[-1] - WIN_SEC)  # 畫面只顯示最後 WIN_SEC 秒
                show = t >= t_left
                line_raw.set_data(t[show], y[show])
                ax_raw.set_ylim(y[show].min() - 5, y[show].max() + 5)
                line_f.set_data(t[show], yf[show])
                pk = peaks[t[peaks] >= t_left]
                dots.set_data(t[pk], yf[pk])
                lim = max(1.0, np.abs(yf[show]).max() * 1.2)
                ax_f.set_ylim(-lim, lim)
                ax_raw.set_xlim(t_left, t_left + WIN_SEC)
                bpm_text = f"{bpm:.0f}" if bpm else "--"
                if not ready:
                    title.set_text(f"Collecting data... {t[-1] - t[0]:.1f} s")
                else:
                    # IBI 標準差超過平均的 IBI_CV_MAX，表示漏抓或多抓，這時的 BPM 不可信
                    bad = len(ibi) < 2 or np.std(ibi) / np.mean(ibi) > IBI_CV_MAX
                    title.set_text(f"Heart rate: {'--' if bad else bpm_text} BPM    "
                                   f"(fs = {fs:.1f} Hz)"
                                   + ("\nunreliable: hold finger still, press lightly" if bad else ""))
                    title.set_color("red" if bad else "black")
                fig.canvas.draw()
                if t[-1] - last_print >= 2.0:
                    cv = f"{np.std(ibi) / np.mean(ibi) * 100:4.1f} %" if len(ibi) >= 2 else "--"
                    print(f"t = {t[-1]:6.1f} s  fs = {fs:5.1f} Hz  HR = {bpm_text} BPM  "
                          f"beats = {len(peaks)}  IBI std/mean = {cv}")
                    last_print = t[-1]
            fig.canvas.flush_events()
    except (KeyboardInterrupt, StopIteration):
        print("\nexiting")
    finally:
        source.close()


# ============================================================================
# 延伸 (1)(3)(4)(6)(7)：濾波器、頻譜、信號品質、即時儀表板
# ============================================================================


# ---------------------------------------------------------------- 濾波器
def design_notch(f0=None, fs=None):
    """3 點 FIR 陷波器 h = [1, -2cos(w0), 1]：兩個零點恰好落在單位圓上的 e^{±j w0}，
    把 f0 完全消掉。再除以 DC 增益，讓低頻（脈搏）增益為 1。
    f0 省略時用這個取樣率下燈光的混疊頻率；不需要陷波時回傳 [1]。"""
    fs = fs or FS_NOMINAL
    freqs = [f0] if f0 is not None else notch_freqs(fs)
    return design_notches(freqs, fs)


def design_filter(fs=None, band=None):
    """整體濾波器 = Lesson 8 帶通 * 陷波（兩個 FIR 串接等於係數做卷積），都依 fs 設計。
    band = (高通, 低通)：搖桿調整的截止頻率；省略時用預設 0.67–3.33 Hz。"""
    fs = fs or FS_NOMINAL
    return np.convolve(design_bandpass(fs, band=band), design_notch(fs=fs))


def check_rate(fs, want=None):
    """量到的取樣率和設定值差超過 5% 時提醒（通常是 Arduino 還是舊版 .ino）；回傳是否差太多。"""
    want = want or FS_NOMINAL
    if abs(fs - want) > 0.05 * want:
        print(f"[warn] 設定 {want:g} Hz，但時間戳量到 {fs:.1f} Hz；請重新上傳新版 analogread.ino。"
              f"程式會照實際的 {fs:.1f} Hz 設計濾波器與計算心率。")
        return True
    return False


def filter_signal(y, h):
    """detrend 後以 filtfilt 零相位濾波；資料長度不到 3 倍濾波器長度時回傳 None。"""
    if len(y) <= 3 * len(h):
        return None
    return filtfilt(h, 1.0, detrend(y))


def freq_response(h, fs=None, n=1024):
    fs = fs or FS_NOMINAL
    f, H = freqz(h, 1.0, worN=n, fs=fs)
    return f, H


# ---------------------------------------------------------------- 頻域
def fft_hr(z, fs):
    """Lesson 9 的 FFT 主峰法：只在 40–200 BPM 內找最大峰（遮罩也排除了負頻率）。
    另外回傳頻率解析度（= 60/T BPM）與主峰 / 次峰的幅度比，作為可信度佐證。"""
    spec = np.abs(np.fft.fft(z))
    freq = np.fft.fftfreq(len(z)) * fs
    band = (freq >= BAND[0]) & (freq <= BAND[1])
    if not band.any():
        return None
    idx = np.flatnonzero(band)                 # 帶內索引換算回原始索引
    bpm = freq[idx[np.argmax(spec[band])]] * 60
    cand, _ = find_peaks(spec[band])
    amps = np.sort(spec[band][cand])[::-1]
    ratio = amps[0] / amps[1] if len(amps) >= 2 else np.inf
    return dict(bpm=bpm, res=fs / len(z) * 60, ratio=ratio,
                freq=freq[band], spec=spec[band])


def spectrum_db(y, fs, nfft=None):
    """畫面顯示用：detrend、加 Hann 窗後做 FFT，回傳 (頻率, 幅度 dB)，看得到燈光混疊干擾。
    nfft 至少 2048 且不小於資料長度（取樣率高時資料變長，不能被截掉）。"""
    nfft = nfft or max(2048, 1 << int(np.ceil(np.log2(max(len(y), 2)))))
    y = detrend(y) * np.hanning(len(y))
    f = np.fft.rfftfreq(nfft, 1 / fs)
    mag = np.abs(np.fft.rfft(y, nfft)) / len(y)
    return f, 20 * np.log10(mag + 1e-6)


# ---------------------------------------------------------------- 信號品質
def signal_quality(raw, z, t_peaks, bpm_peak, fft, fs=None):
    """回傳 (是否可靠, 警告文字列表)。振幅與飽和門檻是經驗值，可依自己的感測器調整。"""
    warnings = []
    _, ibi = bpm_from_peaks(t_peaks)
    amp = float(np.percentile(z, 95) - np.percentile(z, 5))
    sat = float(np.mean((raw <= 2) | (raw >= 1021)))

    # 手指移動或按壓力道改變時，原始信號會在零點幾秒內跳動幾十到上百個 ADC 值，
    # 帶通濾波器遇到這種階梯會「振鈴」，產生幾個很大的假波峰。
    lag = max(1, int(round(0.2 * (fs or FS_NOMINAL))))     # 0.2 秒的樣本數（100 Hz 時 20 點）
    jump = float(np.max(np.abs(raw[lag:] - raw[:-lag]))) if len(raw) > lag else 0.0
    if jump > MOTION_ADC:
        warnings.append(f"Motion / pressure change ({jump:.0f} ADC in 0.2 s), hold still")
    if amp < MIN_PULSE_ADC:
        # 10 位元 ADC 一格約 4.9 mV；起伏只有一兩格時，看到的是量化雜訊，不是脈搏
        warnings.append(f"Pulse too small ({amp:.1f} ADC p-p): move finger to cover LED, "
                        f"press lighter, shade from room light")
        return False, warnings
    if sat > 0.01:
        warnings.append("ADC saturated (press lighter)")
    if len(ibi) < 3:
        warnings.append("Too few beats")
    else:
        cv = np.std(ibi) / np.mean(ibi)
        if cv > IBI_CV_MAX:
            warnings.append(f"IBI std {cv*100:.0f}% of mean (missed/extra beats)")
    if fft and bpm_peak and abs(bpm_peak - fft["bpm"]) > PEAK_FFT_BINS * fft["res"]:
        warnings.append(f"peak vs FFT differ {abs(bpm_peak - fft['bpm']):.0f} BPM "
                        f"(> {PEAK_FFT_BINS:g} bins = {PEAK_FFT_BINS * fft['res']:.0f})")
    if fft and fft["ratio"] < PEAK_RATIO_MIN:
        warnings.append(f"FFT peak not dominant (ratio {fft['ratio']:.2f})")
    return (not warnings), warnings




def draw_zplane(a, h, fs, freqs, art=None, band=None):
    """延伸 (5)：畫 FIR 的零點（極點都在 z = 0）。陷波器 h = [1, -2cos w0, 1] 的零點
    e^{±j w0} 落在單位圓上、角度 w0 = 2π f0 / fs，正好對應要抑制的頻率 f0。
    art 給定時另外畫帶通 FIR 的零點（藍點）與高通／低通截止角度（綠線），
    搖桿改截止頻率時由 update_zplane() 重算：通帶那一段圓弧上沒有零點，截止頻率移動，空隙就跟著移動。"""
    zeros = np.roots(h) if len(h) > 1 else np.array([])
    a.add_patch(plt.Circle((0, 0), 1, fill=False, color="0.5"))
    a.axhline(0, color="0.8", lw=0.8)
    a.axvline(0, color="0.8", lw=0.8)
    a.plot(zeros.real, zeros.imag, "o", mfc="none", mec="r", ms=9, mew=2)
    a.plot([0], [0], "bx", ms=9, mew=2)
    for f0 in freqs:
        w0 = 2 * np.pi * f0 / fs
        a.plot([0, np.cos(w0)], [0, np.sin(w0)], "r:", lw=1)
        a.annotate(f"{f0:g} Hz\n(2π·{f0:g}/{fs:.0f} = {np.degrees(w0):.0f}°)",
                   (np.cos(w0), np.sin(w0)), xytext=(9, -6), textcoords="offset points",
                   fontsize=7, va="top")
    a.text(1.05, 0.05, "0 Hz", fontsize=7)
    a.text(-1.05, 0.05, f"{fs / 2:.0f} Hz", fontsize=7, ha="right")
    if not freqs:
        a.text(0, -0.35, f"no notch: lamp alias {lamp_alias(fs):.0f} Hz\ntoo close to HR band",
               fontsize=7, ha="center")
    ztxt = f"|z| = {np.abs(zeros).mean():.3f}" if len(zeros) else "none"
    zinfo = a.text(0.98, 0.03, f"o zeros {ztxt}\nx poles at 0 (x{len(h) - 1})",
                   transform=a.transAxes, fontsize=7, ha="right", va="bottom")
    a.set(title="(5) Notch FIR zeros on z-plane", xlabel="Re z", ylabel="Im z",
          xlim=(-1.7, 2.9), ylim=(-1.25, 1.25), aspect="equal")
    if art is None:
        return
    a.set_title("(5) FIR zeros: band-pass (blue) + notch (red)")
    # 通帶在 0.67–3.33 Hz，只佔圓上 2–12°（100 Hz 時），所以右下角放大 z = 1 附近的上半圓
    zinfo.set(x=0.02, y=0.02, ha="left",
              text=f"o notch\n. band-pass ({len(design_bandpass(fs, band=band or BAND)) - 1})")
    ins = a.inset_axes([0.64, 0.03, 0.35, 0.55])
    th = np.linspace(-0.2, np.pi, 400)
    ins.plot(np.cos(th), np.sin(th), color="0.5", lw=1)
    ins.set(xticks=[], yticks=[])
    ins.set_title("zoom: upper half near z = 1", fontsize=6, pad=2)
    art["zi_ax"] = ins
    for k, ax_ in (("z", a), ("zi", ins)):
        art[f"{k}_bp"], = ax_.plot([], [], ".", color="tab:blue", ms=3 if k == "z" else 4)
        art[f"{k}_hp"], = ax_.plot([], [], "--", color="green", lw=1.2)
        art[f"{k}_lp"], = ax_.plot([], [], "--", color="green", lw=1.2)
        art[f"{k}_arc"], = ax_.plot([], [], "-", color="green", lw=3, alpha=0.5)
    art["zi_txt"] = ins.text(0.03, 0.04, "", transform=ins.transAxes, fontsize=6, color="green",
                             bbox=dict(fc="white", ec="none", alpha=0.7, pad=1))
    update_zplane(art, fs, band or BAND)


def update_zplane(art, fs, band):
    """重算帶通 FIR 的零點與截止角度 ω = 2π f / fs（搖桿改 HP / LP 時呼叫）。"""
    if "z_bp" not in art:
        return
    zb = np.roots(design_bandpass(fs, band=band))
    band = clamp_band(band, fs)
    w = [2 * np.pi * f / fs for f in band]
    arc = np.linspace(-w[1], -w[0], 30), np.linspace(w[0], w[1], 30)
    for k in ("z", "zi"):
        art[f"{k}_bp"].set_data(zb.real, zb.imag)
        for name, wi in (("hp", w[0]), ("lp", w[1])):
            art[f"{k}_{name}"].set_data([0, 1.25 * np.cos(wi), np.nan, 0, 1.25 * np.cos(wi)],
                                        [0, 1.25 * np.sin(wi), np.nan, 0, -1.25 * np.sin(wi)])
        th = np.concatenate([arc[0], [np.nan], arc[1]])
        art[f"{k}_arc"].set_data(np.cos(th), np.sin(th))
    wmax = min(np.pi, w[1] * 1.5 + 0.05)          # 放大範圍跟著低通截止角度調整
    art["zi_ax"].set(xlim=(np.cos(wmax) - 0.03, 1.04), ylim=(-0.03, np.sin(min(wmax, np.pi / 2)) + 0.03))
    art["zi_txt"].set_text(f"pass band (no zeros)\nHP {band[0]:.2f} Hz = {np.degrees(w[0]):.1f}°\n"
                           f"LP {band[1]:.2f} Hz = {np.degrees(w[1]):.1f}°")


# ============================================================================
# 即時畫面：六張圖（原始、濾波＋心跳、頻譜、頻率響應、z 平面零點、每拍心率）
# Tkinter 視窗與 matplotlib 視窗共用同一套畫圖程式
# ============================================================================
def filt_title(band, fs):
    nf = notch_freqs(fs)
    notch_txt = f" + {nf[0]:.0f} Hz notch" if nf else ""
    return f"(4) After filter: detrend + FIR {band[0]:.2f}–{band[1]:.2f} Hz{notch_txt} (filtfilt)"


def set_cutoff_marks(art, h, fs, band):
    """搖桿改截止頻率後：更新頻率響應曲線、頻譜與頻率響應上的截止頻率虛線、濾波圖標題。"""
    f, H = freq_response(h, fs)
    art["resp"].set_data(f, 20 * np.log10(np.abs(H) + 1e-9))
    art["resp"].h_obj = h
    for k in ("resp", "spec"):
        art[f"{k}_hp"].set_xdata([band[0], band[0]])
        art[f"{k}_lp"].set_xdata([band[1], band[1]])
    art["resp"].axes.set_title(f"(4) FIR |H|, {len(h)} taps: HP {band[0]:.2f} / LP {band[1]:.2f} Hz")
    art["filt"].axes.set_title(filt_title(band, fs))
    update_zplane(art, fs, band)


def build_figure(h, fs, fig, band=None):
    band = band or BAND
    gs = fig.add_gridspec(3, 2, width_ratios=(1.6, 1), height_ratios=(1, 1, 1.1))
    ax = dict(raw=fig.add_subplot(gs[0, 0]), filt=fig.add_subplot(gs[1, 0]),
              spec=fig.add_subplot(gs[0, 1]), resp=fig.add_subplot(gs[1, 1]),
              trend=fig.add_subplot(gs[2, 0]), zplane=fig.add_subplot(gs[2, 1]))
    ax["filt"].sharex(ax["raw"])
    art = {}
    # 會一直變的線設成 animated，只用 blit 重畫這些線（不重畫座標軸、文字），畫面才順
    art["raw"], = ax["raw"].plot([], [], "b-", lw=1, animated=True)
    ax["raw"].set(title="Raw signal (before filter)", ylabel="ADC value", xlim=(-WIN_SEC, 0))
    art["filt"], = ax["filt"].plot([], [], "g-", lw=1.2, animated=True)
    art["peaks"], = ax["filt"].plot([], [], "rv", ms=6, animated=True)
    nf = notch_freqs(fs)
    ax["filt"].set(title=filt_title(band, fs),
                   xlabel="time relative to now [s]", ylabel="filtered", xlim=(-WIN_SEC, 0))

    art["spec"], = ax["spec"].plot([], [], "k-", lw=1, animated=True)
    art["spec_pk"], = ax["spec"].plot([], [], "rv", ms=8, animated=True)
    ax["spec"].axvspan(*BAND, color="orange", alpha=0.25, label="HR band 40–200 BPM")
    alias = lamp_alias(fs)
    ax["spec"].axvline(alias, color="purple", ls=":",
                       label=f"{alias:.0f} Hz (120 Hz lamp" + (" alias)" if alias != LAMP_HZ else ")"))
    spec_max = spec_xmax(fs)
    ax["spec"].set(title=f"(3) Spectrum of last 10 s (fs {fs:.0f} Hz)", xlabel="f [Hz]",
                   ylabel="dB (re max)", xlim=(0, spec_max), ylim=(-70, 6))
    # 搖桿調整的高通 / 低通截止頻率（綠色虛線），頻譜上看得出哪些頻率被留下來
    art["spec_hp"] = ax["spec"].axvline(band[0], color="green", ls="--", lw=1.2,
                                        label="filter HP / LP (joystick)")
    art["spec_lp"] = ax["spec"].axvline(band[1], color="green", ls="--", lw=1.2)
    ax["spec"].legend(loc="upper right", fontsize=7)

    art["resp"], = ax["resp"].plot([], [], "m-")
    ax["resp"].axvspan(*BAND, color="orange", alpha=0.25)
    art["resp_hp"] = ax["resp"].axvline(band[0], color="green", ls="--", lw=1.2)
    art["resp_lp"] = ax["resp"].axvline(band[1], color="green", ls="--", lw=1.2)
    ax["resp"].set(xlabel="f [Hz]", ylabel="|H| [dB]", xlim=(0, fs / 2), ylim=(-80, 5))
    set_cutoff_marks(art, h, fs, band)

    art["trend"], = ax["trend"].plot([], [], "r.-", animated=True)
    ax["trend"].set(title="(6) Heart rate, updated at every beat",
                    xlabel="time relative to now [s]", ylabel="BPM",
                    xlim=(-TREND_SEC, 0), ylim=(BPM_MIN, BPM_MAX))
    draw_zplane(ax["zplane"], design_notch(fs=fs), fs, nf, art, band)
    for a in ax.values():
        a.grid(True, alpha=0.4)
    return ax, art


def spec_xmax(fs):
    """頻譜圖橫軸上限：看得到心跳頻帶與燈光混疊頻率，不超過 fs/2。"""
    return min(fs / 2, max(25.0, lamp_alias(fs) * 1.15))


def _fit_lim(cur, lo, hi):
    """縱軸範圍加遲滯：資料超出目前範圍、或範圍大到超過需要的 3 倍才改。
    回傳新範圍；不用改時回傳 None（不用改就不必整張重畫）。"""
    span = max(hi - lo, 1e-6)
    if cur[0] <= lo and cur[1] >= hi and (cur[1] - cur[0]) <= 3 * span + 4:
        return None
    pad = 0.25 * span + 2
    return lo - pad, hi + pad


def update_figure(ax, art, r):
    """把 HRMonitor 的最新結果畫到六張圖上。橫軸都是「相對現在的秒數」，固定不動；
    回傳 True 表示縱軸範圍改了，需要整張重畫一次，否則只要 blit 線條。"""
    t, y = r["t"], r["y"]
    if len(t) < 2:
        return False
    rescale = False
    h = r.get("h")
    if h is not None and h is not getattr(art["resp"], "h_obj", None) and r.get("band"):
        set_cutoff_marks(art, h, r["h_fs"], r["band"])   # 截止頻率改了：靜態圖要整張重畫
        rescale = True
    show = t >= t[-1] - WIN_SEC
    tr = t[show] - t[-1]
    art["raw"].set_data(tr, y[show])
    new = _fit_lim(ax["raw"].get_ylim(), y[show].min(), y[show].max())
    if new:
        ax["raw"].set_ylim(new)
        rescale = True
    if not r["ready"]:
        return rescale
    z, pk = r["z"], r["peaks"]
    art["filt"].set_data(tr, z[show])
    pk = pk[t[pk] >= t[-1] - WIN_SEC]
    art["peaks"].set_data(t[pk] - t[-1], z[pk])
    m = max(1.0, np.abs(z[show]).max())
    new = _fit_lim(ax["filt"].get_ylim(), -m, m)
    if new:
        lim = max(abs(new[0]), abs(new[1]))
        ax["filt"].set_ylim(-lim, lim)
        rescale = True
    f, mag = r["spec_f"], r["spec_db"]
    mag = mag - mag[f <= spec_xmax(r["fs"])].max()   # 以最大值為 0 dB，縱軸就能固定
    art["spec"].set_data(f, mag)
    if r["fft"]:
        k = np.argmin(abs(f - r["fft"]["bpm"] / 60))
        art["spec_pk"].set_data([f[k]], [mag[k] + 3])
    bt, bb = np.array(r["beat_t"]), np.array(r["beat_bpm"])
    if len(bt):
        keep = bt >= t[-1] - TREND_SEC
        art["trend"].set_data(bt[keep] - t[-1], bb[keep])
    return rescale


class Blitter:
    """只重畫會動的線：背景（座標軸、文字、靜態圖）存起來，每次貼回背景再畫線。"""

    def __init__(self, canvas, fig, art):
        self.canvas, self.fig = canvas, fig
        self.artists = [a for a in art.values() if hasattr(a, "get_animated") and a.get_animated()]
        self.bg = None
        canvas.mpl_connect("draw_event", self._on_draw)

    def set_artists(self, art):
        """換了一整組圖（例如取樣率改變後重建圖）時更新要 blit 的線。"""
        self.artists = [a for a in art.values() if hasattr(a, "get_animated") and a.get_animated()]
        self.bg = None

    def _on_draw(self, event):
        self.bg = self.canvas.copy_from_bbox(self.fig.bbox)
        self._draw_artists()

    def _draw_artists(self):
        for a in self.artists:
            self.fig.draw_artist(a)

    def update(self, full=False):
        if full or self.bg is None:
            self.canvas.draw()                       # 會觸發 _on_draw 重新存背景
            return
        self.canvas.restore_region(self.bg)
        self._draw_artists()
        self.canvas.blit(self.fig.bbox)


def status_text(r):
    """回傳 (心率字串, 是否可靠, 警告列表, 細節字串)。"""
    if not r.get("ready"):
        return "--", None, [f"收集資料中... {r.get('elapsed', 0):.1f} s（需要約 6 秒）"], ""
    bpm = r["bpm_now"]
    fft = r["fft"]
    peak_txt = f"{r['bpm_peak']:.0f}" if r["bpm_peak"] else "--"
    fft_txt = f"{fft['bpm']:.0f}±{fft['res'] / 2:.0f}" if fft else "--"
    detail = f"peak {peak_txt} / FFT {fft_txt} BPM / fs {r['fs']:.1f} Hz"   # 圖上用英文，避免缺中文字型
    if r.get("band"):
        detail += f" / HP {r['band'][0]:.2f} LP {r['band'][1]:.2f} Hz"
    return (f"{bpm:.0f}" if bpm else "--"), r["ok"], r["warns"], detail


# ============================================================================
# 背景讀取與分析核心：一個執行緒讀資料（同時寫 CSV），一個執行緒分析；
# 視窗、手機網頁都讀同一份最新結果，所以可以同時開著
# ============================================================================
class HRMonitor:
    def __init__(self, buf_sec=BUF_SEC, fs=None):
        fs = fs or FS_NOMINAL
        self.fs_set = fs
        self.fs_warned = False
        # 緩衝區以最高取樣率配置，分析時再只取最近 buf_sec 秒：Arduino 實際取樣率
        # 和設定不同（例如還是舊版 .ino）時，仍然保有完整的 10 秒
        n = int(max(fs, FS_MAX) * buf_sec * 1.1)
        self.ts, self.ys = deque(maxlen=n), deque(maxlen=n)
        self.beat_t, self.beat_bpm = [], []
        self.last_beat = None
        self.n_reject = 0
        self.band = tuple(BAND)                      # (高通, 低通)：搖桿或滑桿即時調整
        self.band_rev = 0                            # 每改一次加 1，分析執行緒看到就重新設計濾波器
        self.h_rev = 0
        self.joy_last = None                         # 上一筆搖桿資料的時間（算「推多久」用）
        self.joy_state = dict(x=None, y=None, sw=1, connected=False)
        self.h, self.h_fs = design_filter(fs), fs
        self.lock = threading.Lock()
        self.latest = dict(ready=False, t=np.array([]), y=np.array([]), elapsed=0.0)

    def add(self, t, adc):
        with self.lock:
            self.ts.append(t)
            self.ys.append(adc)

    # ------------------------------------------------ 搖桿 / 滑桿調整截止頻率
    def set_band(self, hp=None, lp=None):
        """設定（高通, 低通）截止頻率 Hz，自動限制範圍；回傳實際套用的值。"""
        with self.lock:
            hp = self.band[0] if hp is None else hp
            lp = self.band[1] if lp is None else lp
            band = clamp_band((hp, lp), self.h_fs)
            if band != self.band:
                self.band = band
                self.band_rev += 1
            return self.band

    def reset_band(self):
        return self.set_band(*BAND)

    def nudge_band(self, hp_factor=1.0, lp_factor=1.0):
        """鍵盤方向鍵：截止頻率乘上一個倍數（對數刻度）。"""
        hp, lp = self.band
        return self.set_band(hp * hp_factor, lp * lp_factor)

    def joystick(self, x, y, sw=1, now=None):
        """Arduino 傳來的搖桿 ADC 值（0–1023，中間約 512）。搖桿放開會回中，所以用速度控制：
        偏離中間越多改得越快，推到底每秒 ×2^JOY_OCT_PER_SEC；按下按鍵（sw = 0）回到預設。"""
        now = time.perf_counter() if now is None else now
        dt = 0.0 if self.joy_last is None else min(now - self.joy_last, 0.2)
        self.joy_last = now
        pressed = sw == 0 and self.joy_state.get("sw", 1) != 0
        self.joy_state = dict(x=x, y=y, sw=sw, connected=True)
        if pressed:
            self.reset_band()
            return

        def speed(v, invert):
            d = (v - JOY_CENTER) * (-1 if invert else 1)
            if abs(d) <= JOY_DEAD:
                return 0.0
            return np.sign(d) * (abs(d) - JOY_DEAD) / (JOY_CENTER - JOY_DEAD)

        ux, uy = speed(x, JOY_INVERT_X), speed(y, JOY_INVERT_Y)
        if dt > 0 and (ux or uy):
            k = JOY_OCT_PER_SEC * dt
            self.nudge_band(2 ** (ux * k), 2 ** (uy * k))

    def run(self, stop_event, period=0.12):
        """分析執行緒：每 period 秒分析一次，結果放在 self.latest。"""
        while not stop_event.is_set():
            try:
                self.latest = self.update()
            except Exception as exc:          # 分析出錯不要讓整個程式停掉
                print(f"[warn] 分析錯誤：{exc}")
            stop_event.wait(period)

    def update(self):
        with self.lock:
            t = np.fromiter(self.ts, float)
            y = np.fromiter(self.ys, float)
        if len(t) < 2:
            return dict(ready=False, t=t, y=y, elapsed=0.0, band=self.band,
                        joy=dict(self.joy_state))
        m = t >= t[-1] - BUF_SEC                     # 只用最近 BUF_SEC 秒
        t, y = t[m], y[m]
        fs = measured_fs(t)
        if len(t) > fs * 2:
            # 取樣率（量測值）和濾波器設計時差超過 1%：依新的取樣率重新設計帶通＋陷波
            if abs(fs - self.h_fs) > max(0.5, 0.01 * fs):
                self.band = clamp_band(self.band, fs)
                self.h, self.h_fs = design_filter(fs, self.band), fs
            if not self.fs_warned and t[-1] - t[0] > 3:
                self.fs_warned = check_rate(fs, self.fs_set) or True
        with self.lock:
            band, rev = self.band, self.band_rev
        if rev != self.h_rev:                        # 搖桿改了截止頻率：重新設計 FIR
            self.h_rev = rev
            self.h = design_filter(self.h_fs, band)
        extra = dict(band=band, joy=dict(self.joy_state))
        z = filter_signal(y, self.h)
        if z is None:
            return dict(ready=False, t=t, y=y, fs=fs, h=self.h, h_fs=self.h_fs,
                        elapsed=t[-1] - t[0], **extra)

        peaks = detect_beats(z, fs)
        tp = t[peaks]
        fft = fft_hr(z, fs)
        bpm_peak, _ = bpm_from_peaks(tp)
        ok, warns = signal_quality(y, z, tp, bpm_peak, fft, fs)
        self._update_beats(t, tp, ok, fft)

        recent = [v for v in self.beat_bpm[-HR_AVG_BEATS:] if not np.isnan(v)]
        fresh = (self.beat_t and not np.isnan(self.beat_bpm[-1])
                 and t[-1] - self.beat_t[-1] < 3.0)
        bpm_now = float(np.median(recent)) if (ok and fresh and recent) else None
        f, mag = spectrum_db(y, fs)
        return dict(ready=True, t=t, y=y, z=z, fs=fs, h=self.h, h_fs=self.h_fs,
                    peaks=peaks, fft=fft,
                    bpm_peak=bpm_peak, bpm_now=bpm_now, ok=ok, warns=warns,
                    spec_f=f, spec_db=mag, beat_t=list(self.beat_t),
                    beat_bpm=list(self.beat_bpm), elapsed=t[-1] - t[0], **extra)

    def _update_beats(self, t, tp, ok, fft):
        """延伸 (6)：每出現一個確定的新波峰（離資料尾端 0.5 s 以上）就更新一次 BPM；
        信號不可靠時不更新、趨勢線斷開；和最近幾拍差太多的視為誤抓。"""
        confirmed = tp[tp < t[-1] - 0.5]
        if len(confirmed) < 2 or (self.last_beat is not None
                                  and confirmed[-1] <= self.last_beat + 0.2):
            return
        new_bpm = 60.0 / (confirmed[-1] - confirmed[-2])
        recent = [v for v in self.beat_bpm[-HR_AVG_BEATS:] if not np.isnan(v)]
        ref = np.median(recent) if recent else (fft["bpm"] if fft else new_bpm)
        if not ok:
            if self.beat_bpm and not np.isnan(self.beat_bpm[-1]):
                self.beat_t.append(confirmed[-1])
                self.beat_bpm.append(np.nan)
        elif BPM_MIN <= new_bpm <= BPM_MAX and (
                abs(new_bpm - ref) <= BEAT_DEV_MAX * ref or self.n_reject >= 3):
            self.beat_t.append(confirmed[-1])
            self.beat_bpm.append(new_bpm)
            self.n_reject = 0
        else:
            self.n_reject += 1
        self.last_beat = confirmed[-1]


class Session:
    """一次量測：讀取執行緒（同時寫 CSV）＋分析執行緒。"""

    def __init__(self, port=None, demo=False, csv_path=None, fs=None):
        self.fs = set_sample_rate(fs or FS_NOMINAL)
        self.monitor = HRMonitor(fs=self.fs)
        self.port, self.demo, self.csv_path = port, demo, csv_path
        self.stop_event = threading.Event()
        self.error = None
        self.flush_now = False
        self.threads = [threading.Thread(target=self._read, daemon=True),
                        threading.Thread(target=self.monitor.run, args=(self.stop_event,),
                                         daemon=True)]

    def start(self):
        for th in self.threads:
            th.start()
        return self

    def stop(self):
        self.stop_event.set()

    def _read(self):
        csv_file = writer = None
        n_written = 0
        try:
            source = (demo_source(fs=self.fs) if self.demo
                      else serial_source(self.port, fs=self.fs, on_joy=self.monitor.joystick))
            if self.csv_path:
                csv_file = open(self.csv_path, "w", newline="", encoding="utf-8")
                writer = csv.writer(csv_file)
                writer.writerow(["micros", "t_s", "adc", "pc_time_s"])
            for sample in source:
                if self.stop_event.is_set():
                    break
                if sample is None:
                    time.sleep(0.005)
                    continue
                t_s, adc, tick, pc_time = sample
                self.monitor.add(t_s, adc)
                if writer:
                    writer.writerow([tick, f"{t_s:.6f}", adc, f"{pc_time:.6f}"])
                    n_written += 1
                    if self.flush_now or n_written % max(1, int(self.fs)) == 0:   # 約每秒寫進檔案一次
                        csv_file.flush()
                        self.flush_now = False
            source.close()
        except Exception as exc:          # 例如埠號錯誤、序列埠被佔用
            self.error = exc
        finally:
            if csv_file:
                csv_file.close()


def default_csv_name():
    return datetime.datetime.now().strftime("record_%Y%m%d_%H%M%S.csv")


# ============================================================================
# 延伸 (9)(10)：Flask 網頁儀表板，和視窗同時在背景執行，手機用 WiFi 觀看
# 用 Server-Sent Events 由伺服器主動推播；網頁圖表用瀏覽器內建 canvas，不需網路
# ============================================================================
PUSH_SEC = 0.25
DASHBOARD_HTML = os.path.join(os.path.dirname(os.path.abspath(__file__)), "dashboard.html")


def load_page():
    """手機網頁（雲端 cloud/app.py 也用同一個檔案）。"""
    try:
        with open(DASHBOARD_HTML, encoding="utf-8") as f:
            return f.read()
    except OSError:
        return ("<meta charset='utf-8'><h3>找不到 dashboard.html，請把它放在 heart_monitor.py 同一個資料夾</h3>")


def web_payload(r):
    """把分析結果整理成網頁要的 JSON（只送最後 WIN_SEC 秒，降為 50 點/秒）。"""
    t, y = r["t"], r["y"]
    out = dict(ready=bool(r.get("ready")), elapsed=round(float(r.get("elapsed", 0)), 1))
    if r.get("band"):
        out.update(hp=round(r["band"][0], 3), lp=round(r["band"][1], 3),
                   joy=bool(r.get("joy", {}).get("connected")))
    if len(t) < 2:
        return out
    step = max(1, int(round(measured_fs(t) / 50)))      # 不管取樣率多少，都降成約 50 點/秒
    show = np.flatnonzero(t >= t[-1] - WIN_SEC)[::step]
    out.update(t=np.round(t[show] - t[-1], 3).tolist(), raw=y[show].tolist())
    if not r["ready"]:
        return out
    z = r["z"]
    pk = r["peaks"][t[r["peaks"]] >= t[-1] - WIN_SEC]
    fft = r["fft"]
    keep = [i for i, bt in enumerate(r["beat_t"]) if bt >= t[-1] - 60]
    out.update(
        filt=np.round(z[show], 3).tolist(),
        peaks_t=np.round(t[pk] - t[-1], 3).tolist(), peaks_z=np.round(z[pk], 3).tolist(),
        bpm=None if r["bpm_now"] is None else round(r["bpm_now"]),
        bpm_peak=None if r["bpm_peak"] is None else round(r["bpm_peak"]),
        bpm_fft=None if not fft else round(fft["bpm"]),
        fs=round(r["fs"], 1), ok=bool(r["ok"]), warns=r["warns"],
        trend_t=[round(r["beat_t"][i] - t[-1], 2) for i in keep],
        trend_bpm=[None if np.isnan(r["beat_bpm"][i]) else round(r["beat_bpm"][i], 1)
                   for i in keep],
    )
    return out


def lan_ip():
    """找出本機在區域網路上的 IP（UDP connect 不會真的送出封包）。"""
    try:
        with socket.socket(socket.AF_INET, socket.SOCK_DGRAM) as s:
            s.connect(("10.255.255.255", 1))
            return s.getsockname()[0]
    except OSError:
        return "127.0.0.1"


class WebServer:
    """在背景執行緒跑 Flask；get_session() 回傳目前的量測（可能換來換去）。"""

    def __init__(self, get_session, port=5000):
        self.get_session, self.port = get_session, port
        self.url = None
        self.error = None
        self._advisor = None

    def advisor(self):
        if self._advisor is None:
            sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
            from gemini_ai import GeminiAdvisor
            self._advisor = GeminiAdvisor()
        return self._advisor

    def start(self):
        try:
            from flask import Flask, Response
        except ImportError:
            self.error = "沒有安裝 flask（pip install flask），手機網頁功能關閉"
            print("[info] " + self.error)
            return self
        import logging
        logging.getLogger("werkzeug").setLevel(logging.ERROR)
        app = Flask(__name__)

        def payload():
            sess = self.get_session()
            if sess is None:
                return dict(ready=False, elapsed=0, error="電腦端尚未開始量測")
            if sess.error:
                return dict(ready=False, elapsed=0, error=str(sess.error))
            return web_payload(sess.monitor.latest)

        @app.route("/")
        def index():
            return load_page()

        @app.route("/api/ai", methods=["POST"])
        def ai():
            # 延伸：Gemini AI 解說（需要環境變數 GEMINI_API_KEY）
            from flask import jsonify, request
            sess = self.get_session()
            if sess is None:
                return jsonify(error="電腦端尚未開始量測")
            q = (request.get_json(silent=True) or {}).get("question")
            try:
                return jsonify(self.advisor().analyse(web_payload(sess.monitor.latest), question=q))
            except Exception as exc:
                return jsonify(error=str(exc))

        @app.route("/stream")
        def stream():
            def gen():
                while True:
                    yield f"data: {json.dumps(payload())}\n\n"
                    time.sleep(PUSH_SEC)
            return Response(gen(), mimetype="text/event-stream",
                            headers={"Cache-Control": "no-cache"})

        def serve():
            try:
                app.run(host="0.0.0.0", port=self.port, threaded=True, use_reloader=False)
            except OSError as exc:
                self.error = f"網頁伺服器無法啟動：{exc}"
                print("[warn] " + self.error)

        threading.Thread(target=serve, daemon=True).start()
        self.url = f"http://{lan_ip()}:{self.port}"
        print(f"手機（同一個 WiFi）打開 {self.url}　電腦上打開 http://127.0.0.1:{self.port}")
        return self



class CloudUploader:
    """把儀表板資料每秒上傳到雲端伺服器（cloud/app.py，部署在 Google Cloud Run），
    任何地方的手機或電腦打開雲端網址就能看即時心率，並請 Gemini AI 分析。
    token 要和雲端的 UPLOAD_TOKEN 環境變數一樣，避免別人上傳假資料。"""

    def __init__(self, get_session, url, token, period=1.0):
        self.get_session = get_session
        self.url = url.rstrip("/") + "/api/push"
        self.token = token or ""
        self.period = period
        self.status = "雲端：連線中..."
        self.n_ok = 0

    def start(self):
        threading.Thread(target=self._loop, daemon=True).start()
        print(f"資料同步上傳到雲端 {self.url}")
        return self

    def _loop(self):
        import urllib.error
        import urllib.request
        fails = 0
        while True:
            sess = self.get_session()
            if sess is not None and not sess.error:
                body = json.dumps(web_payload(sess.monitor.latest)).encode("utf-8")
                req = urllib.request.Request(self.url, data=body, method="POST", headers={
                    "Content-Type": "application/json", "X-Upload-Token": self.token})
                try:
                    with urllib.request.urlopen(req, timeout=8) as resp:
                        resp.read()
                    self.n_ok += 1
                    fails = 0
                    self.status = "雲端：同步中"
                except urllib.error.HTTPError as exc:
                    fails += 1
                    self.status = ("雲端：token 不對（檢查 --cloud-token 與 UPLOAD_TOKEN）"
                                   if exc.code in (401, 403) else f"雲端：錯誤 {exc.code}")
                except Exception as exc:          # 沒網路、雲端在冷啟動
                    fails += 1
                    self.status = f"雲端：連不到（{type(exc).__name__}），重試中"
                if fails in (1, 10):
                    print(f"[warn] {self.status}")
            # 連續失敗時拉長間隔（最多 10 秒），不要一直打
            time.sleep(min(10.0, self.period * (1 + fails)))


# ============================================================================
# 延伸 (1)(2)(4)(5) 與探究 (E)：CSV 離線分析
# ============================================================================
OFFLINE_WIN = 10.0   # Lesson 9-3：10 秒一窗


def offline_load_csv(path):
    d = np.genfromtxt(path, delimiter=",", names=True)
    return d["micros"].astype(np.int64), d["adc"].astype(float), d["pc_time_s"]


def offline_make_demo(seconds=60.0, seed=1):
    """模擬資料。仿 Lab 9-3 在 30–40 秒加入「手指移動」雜訊；電腦接收時間模擬 USB 成批到達。"""
    rng = np.random.default_rng(seed)
    gen = demo_source(bpm=75, realtime=False, seed=seed)
    rows = [next(gen) for _ in range(int(seconds * FS_NOMINAL))]   # 用設定的取樣率模擬
    micros = np.array([r[2] for r in rows], dtype=np.int64)
    adc = np.array([r[1] for r in rows], dtype=float)
    t = np.array([r[0] for r in rows])
    m = (t >= 30) & (t < 40)
    adc[m] += rng.normal(0, 12, m.sum())
    pc = t + 0.004 + np.abs(rng.normal(0, 0.003, len(t)))
    pc = np.maximum.accumulate(np.ceil(pc / 0.016) * 0.016)   # 約每 16 ms 一批送達
    return micros, adc, pc


def timestamps_to_seconds(micros):
    """用 2**32 取餘數處理 micros() 回捲；異常的間隔（重開機）以標稱間隔取代。"""
    dt = np.diff(micros) % 2**32
    bad = (dt == 0) | (dt > 1_000_000)
    good = dt[~bad]
    dt = np.where(bad, np.median(good) if len(good) else 1e6 / FS_NOMINAL, dt)
    return np.concatenate([[0.0], np.cumsum(dt) / 1e6]), dt, int(bad.sum())


def design_notches(freqs, fs):
    """每個要抑制的頻率放一對單位圓上的零點 e^{±j w0}；多個陷波器串接 = 係數卷積。"""
    h = np.array([1.0])
    for f0 in freqs:
        w0 = 2 * np.pi * f0 / fs
        h = np.convolve(h, [1.0, -2 * np.cos(w0), 1.0])
    return h / h.sum()


def offline_analyse(t, y, fs, h):
    """單段資料的完整流程：前處理 → 波峰間期法 → FFT 主峰法。"""
    z = filter_signal(y, h)
    if z is None:
        return None
    peaks = detect_beats(z, fs)
    bpm_peak, ibi = bpm_from_peaks(t[peaks])
    return dict(z=z, peaks=peaks, ibi=ibi, bpm_peak=bpm_peak, fft=fft_hr(z, fs))


def offline_main(args):
    """(1)(2)(4)(5)(E) CSV 離線分析，輸出格式對應 Lab 8-4、9-1、9-2、9-3。"""

    micros, adc, pc = offline_make_demo() if args.demo else offline_load_csv(args.csv)
    out = args.out or ("demo_analysis" if args.demo else os.path.splitext(args.csv)[0])
    os.makedirs(out, exist_ok=True)

    # ---- 取樣率由時間戳算出
    t, dt_us, n_bad = timestamps_to_seconds(micros)
    fs = (len(t) - 1) / (t[-1] - t[0])
    print(f"樣本數 {len(t)}，長度 {t[-1]:.1f} s，量測取樣率 fs = {fs:.3f} Hz，"
          f"時間戳異常 {n_bad} 處")

    # ---- 濾波器：Lesson 8 帶通 * 陷波（依量測 fs 設計；沒指定陷波頻率時用燈光混疊頻率）
    if args.notch is None:
        args.notch = notch_freqs(fs)
        print(f"陷波頻率依取樣率自動選：120 Hz 燈光混疊到 {lamp_alias(fs):.1f} Hz"
              + ("" if args.notch else "（太接近心跳頻帶，不放陷波器）"))
    b = design_bandpass(fs)
    h_notch = design_notches(args.notch, fs) if args.notch else np.array([1.0])
    h = np.convolve(b, h_notch)
    f_test = np.array([0.25, 1.0] + [f for f in (args.notch or [lamp_alias(fs)]) if f < fs / 2])
    _, Ht = freqz(h, 1.0, worN=f_test, fs=fs)
    print("\n[Lab 8-4 式] 濾波器增益："
          + "、".join(f"{f:g} Hz {20*np.log10(abs(x)+1e-12):6.1f} dB" for f, x in zip(f_test, Ht)))

    # ---- 整段分析
    r = offline_analyse(t, adc, fs, h)
    if r is None:
        raise SystemExit("資料太短，至少要超過 3 倍濾波器長度（約 6 秒）")
    z, peaks, ibi = r["z"], r["peaks"], r["ibi"]
    spec = np.abs(np.fft.rfft(z))
    freq = np.fft.rfftfreq(len(z), 1 / fs)
    inband = (freq >= BAND[0]) & (freq <= BAND[1])
    print(f"帶外能量 {(spec[~inband]**2).sum() / (spec**2).sum() * 100:5.2f} %")

    print("\n[Lab 9-1 式] 波峰間期法")
    print(f"心跳次數   : {len(peaks)}")
    if r["bpm_peak"]:
        print(f"平均 IBI   : {ibi.mean():.4f} s")
        print(f"IBI 標準差 : {ibi.std()*1000:.1f} ms（{ibi.std()/ibi.mean()*100:.1f} % of mean，"
              f"超過 10% 表示漏抓或多抓）")
        print(f"BPM        : {r['bpm_peak']:.1f}")

    fft = r["fft"]
    print("\n[Lab 9-2 式] FFT 主峰法")
    print(f"頻率解析度 : {fft['res']:.2f} BPM")
    print(f"主峰       : {fft['bpm']/60:.3f} Hz = {fft['bpm']:.1f} BPM")
    cand, _ = find_peaks(fft["spec"])
    order = cand[np.argsort(fft["spec"][cand])[::-1]]
    for i, k in enumerate(order[:3]):
        print(f"   第 {i+1} 名 {fft['freq'][k]*60:5.1f} BPM  相對幅度 "
              f"{fft['spec'][k] / fft['spec'][order[0]]:.3f}")
    print(f"主峰 / 次峰 : {fft['ratio']:.2f}")

    # ---- Lab 9-3：逐窗判定
    print(f"\n[Lab 9-3 式] 每 {OFFLINE_WIN:g} 秒一窗，兩法差距超過 {PEAK_FFT_BINS:g} 個頻率格判 NG")
    rows = []
    start = 0.0
    while start + OFFLINE_WIN <= t[-1] + 1.5 / fs:
        m = (t >= start) & (t < start + OFFLINE_WIN)
        w = offline_analyse(t[m], adc[m], fs, h)
        if w and w["bpm_peak"]:
            diff = abs(w["bpm_peak"] - w["fft"]["bpm"])
            status = "NG" if diff > PEAK_FFT_BINS * w["fft"]["res"] else "OK"
            rows.append((start + OFFLINE_WIN / 2, w["bpm_peak"], w["fft"]["bpm"], status))
            print(f"{start:4.0f}-{start+OFFLINE_WIN:<4.0f}s beats={len(w['peaks']):2d} "
                  f"peak={w['bpm_peak']:5.1f} FFT={w['fft']['bpm']:5.1f} diff={diff:4.1f} "
                  f"(門檻 {PEAK_FFT_BINS * w['fft']['res']:.1f}) {status}")
        start += OFFLINE_WIN
    n_ng = sum(row[3] == "NG" for row in rows)
    print(f"NG 視窗數 : {n_ng}")

    # fig1：波形與心跳標記
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(12, 6), sharex=True)
    a1.plot(t, adc, "b-", lw=0.7)
    a1.set(title="Raw ADC", ylabel="ADC")
    a2.plot(t, z, "g-", lw=0.8)
    a2.plot(t[peaks], z[peaks], "rv", ms=5, label=f"{len(peaks)} beats")
    a2.set(title=f"detrend + band-pass (filtfilt), peak-interval method: "
                 f"{r['bpm_peak']:.1f} BPM" if r["bpm_peak"] else "Filtered",
           xlabel="t [s]", ylabel="amplitude")
    a2.legend(loc="upper right")
    for a in (a1, a2):
        a.grid(True, alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig1_waveform.png"), dpi=130)

    # fig2：BPM 軸頻譜 + 逐窗比較
    fig, (b1, b2) = plt.subplots(1, 2, figsize=(13, 4.5))
    b1.plot(fft["freq"] * 60, fft["spec"], lw=1)
    b1.axvline(fft["bpm"], color="r", ls="--", lw=1.2, label=f"FFT peak = {fft['bpm']:.1f} BPM")
    b1.set(title="Spectrum in 40–200 BPM", xlabel="heart-rate candidate [BPM]",
           ylabel="magnitude")
    b1.legend(loc="upper right")
    if rows:
        c = np.array([row[0] for row in rows])
        bp = np.array([row[1] for row in rows])
        bf = np.array([row[2] for row in rows])
        ng = np.array([row[3] == "NG" for row in rows])
        b2.plot(c, bp, "o-", label="peak interval")
        b2.plot(c, bf, "s-", label="FFT peak")
        if ng.any():
            b2.scatter(c[ng], bp[ng], marker="x", color="red", s=200, lw=2, zorder=5, label="NG")
        b2.set_title(f"HR per {OFFLINE_WIN:g} s window ({n_ng} NG)")
    b2.set(xlabel="window centre [s]", ylabel="BPM", ylim=(BPM_MIN, BPM_MAX))
    b2.legend(loc="upper right")
    for a in (b1, b2):
        a.grid(True, alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig2_hr_compare.png"), dpi=130)

    # fig3：頻率響應 + z 平面零點
    fig, (c1, c2) = plt.subplots(1, 2, figsize=(12, 5), gridspec_kw=dict(width_ratios=(1.4, 1)))
    for coef, name, style in ((b, f"band-pass ({len(b)} taps)", "b-"),
                              (h_notch, "notch", "g--"), (h, "total", "m-")):
        fr_, H = freqz(coef, 1.0, worN=4096, fs=fs)
        c1.plot(fr_, 20 * np.log10(np.abs(H) + 1e-9), style, label=name)
    c1.axvspan(*BAND, color="orange", alpha=0.25)
    for f0 in args.notch:
        c1.axvline(f0, color="purple", ls=":")
    c1.set(title="Frequency response", xlabel="f [Hz]", ylabel="|H| [dB]",
           xlim=(0, fs / 2), ylim=(-100, 5))
    c1.legend()
    zeros = np.roots(h_notch) if len(h_notch) > 1 else np.array([])
    c2.add_patch(plt.Circle((0, 0), 1, fill=False, color="0.5"))
    c2.plot(zeros.real, zeros.imag, "o", mfc="none", mec="r", ms=10, mew=2, label="zeros")
    c2.plot([0], [0], "x", color="b", ms=10, mew=2,
            label=f"poles at z=0 (order {len(h_notch) - 1})")
    for f0 in args.notch:
        w0 = 2 * np.pi * f0 / fs
        c2.annotate(f"{f0:g} Hz", (np.cos(w0), np.sin(w0)), xytext=(8, 8),
                    textcoords="offset points")
    c2.set(title="Notch FIR zeros on the z-plane", xlabel="Re z", ylabel="Im z",
           xlim=(-1.3, 1.3), ylim=(-1.3, 1.3), aspect="equal")
    c2.axhline(0, color="0.8")
    c2.axvline(0, color="0.8")
    c2.legend(loc="lower left", fontsize=8)
    for a in (c1, c2):
        a.grid(True, alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig3_filter_z.png"), dpi=130)
    print("\n陷波器零點：" + "、".join(f"{zz.real:+.3f}{zz.imag:+.3f}j (|z|={abs(zz):.3f})"
                                for zz in zeros))

    # fig4：時間戳抖動 (E)
    dt_pc = np.diff(pc) * 1e6
    fig, (d1, d2) = plt.subplots(1, 2, figsize=(12, 4))
    d1.hist(dt_us, bins=60, color="b")
    d1.set(title=f"Arduino micros() interval: mean {dt_us.mean():.1f} us, "
                 f"std {dt_us.std():.1f} us", xlabel="dt [us]", ylabel="count")
    d2.hist(dt_pc, bins=60, color="r")
    d2.set(title=f"PC receive-time interval: mean {dt_pc.mean():.0f} us, "
                 f"std {dt_pc.std():.0f} us", xlabel="dt [us]", ylabel="count")
    for a in (d1, d2):
        a.grid(True, alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fig4_timestamp.png"), dpi=130)
    print(f"時間戳間隔標準差：Arduino {dt_us.std():.1f} us，電腦接收 {dt_pc.std():.0f} us")
    print(f"圖已存到 {out}{os.sep}")


# ============================================================================
# 探究 (A)(B)(C)(D)
# ============================================================================
# ---------------------------------------------------------------- 資料
def explore_load_csv(path):
    """讀 CSV，時間軸由 Arduino micros 算出（處理回捲），回傳 (t 秒, adc, fs)。"""
    d = np.genfromtxt(path, delimiter=",", names=True)
    micros = d["micros"].astype(np.int64)
    dt = np.diff(micros) % 2**32
    dt = np.where((dt == 0) | (dt > 1_000_000), int(np.median(dt)) if len(dt) else 10_000, dt)
    t = np.concatenate([[0.0], np.cumsum(dt) / 1e6])
    return t, d["adc"].astype(float), (len(t) - 1) / t[-1]


def synth(seconds=60, fs=100.0, bpm=75, dc=500, ac=10, noise=0.8, lamp=0.0,
          drift=8, seed=0):
    """模擬感測器：脈搏（主波＋重搏波）、呼吸性心率變化、漂移、雜訊、120 Hz 燈光，再量化成整數。"""
    rng = np.random.default_rng(seed)
    t = np.arange(int(seconds * fs)) / fs
    inst = bpm / 60 * (1 + 0.04 * np.sin(2 * np.pi * 0.25 * t))   # 心率隨呼吸起伏
    ph = 2 * np.pi * np.cumsum(inst) / fs
    pulse = np.sin(ph) + 0.4 * np.sin(2 * ph - 0.8)
    y = (dc + ac / 2.6 * pulse + drift * np.sin(2 * np.pi * 0.05 * t)
         + lamp * np.sin(2 * np.pi * 120 * (t + rng.normal(0, 4e-6, len(t))))
         + rng.normal(0, noise, len(t)))
    return t, np.clip(np.round(y), 0, 1023), fs


# ---------------------------------------------------------------- 分析
def explore_analyse(t, y, fs):
    """Lesson 8/9 流程，但濾波器依取樣率調整：長度約 2 秒、上限頻率不超過 0.48 fs（接近 Nyquist）。"""
    hi = min(BPM_MAX / 60, 0.48 * fs)
    lo = BPM_MIN / 60
    out = dict(fs=fs, bpm_peak=np.nan, bpm_fft=np.nan, cv=np.nan, beats=0, z=None)
    if hi <= lo * 1.2:
        return out                            # 取樣率太低，連心跳頻帶都放不下
    taps = int(2 * fs) | 1                    # 100 Hz 時 = 201，與 Lesson 8 相同
    b = firwin(taps, [lo, hi], fs=fs, pass_zero=False)
    if len(y) <= 3 * taps:
        return out
    z = filtfilt(b, 1.0, detrend(y))
    peaks, _ = find_peaks(z, distance=max(1, int(fs * 60 / BPM_MAX)),
                          prominence=0.35 * np.std(z))
    spec = np.abs(np.fft.fft(z))
    freq = np.fft.fftfreq(len(z)) * fs
    band = (freq >= lo) & (freq <= hi)
    out.update(z=z, peaks=peaks, beats=len(peaks),
               bpm_fft=freq[np.flatnonzero(band)[np.argmax(spec[band])]] * 60)
    if len(peaks) >= 3:
        ibi = np.diff(t[peaks])
        out.update(bpm_peak=60 / ibi.mean(), cv=ibi.std() / ibi.mean())
    return out


def amp_spectrum_db(y, fs, nfft=None):
    y = detrend(y) * np.hanning(len(y))
    nfft = nfft or max(4096, 1 << int(np.ceil(np.log2(len(y)))))
    f = np.fft.rfftfreq(nfft, 1 / fs)
    return f, 20 * np.log10(np.abs(np.fft.rfft(y, nfft)) / len(y) + 1e-6)


def outdir(name):
    d = f"explore_{name}"
    os.makedirs(d, exist_ok=True)
    return d


# ---------------------------------------------------------------- (A)
RATE_SWEEP = (50, 25, 20, 15, 12, 10, 9, 8, 7, 6, 5.5, 5, 4.5, 4, 3.5, 3, 2.75, 2.5, 2.25, 2, 1.75, 1.5)
RATE_PHASES = 5          # 每個取樣率試幾種起始相位（低取樣率時，取到波形的哪個位置會影響結果）


def resample_at(t, y, fs_new, phase=0.0, antialias=False, fs=None):
    """模擬「Arduino 直接用 fs_new 取樣」：在 t0 + phase/fs_new + n/fs_new 的時刻，取最接近的原始樣本
    （原始 100 Hz 時時間誤差 ≤ 5 ms）。可以不是整數倍降取樣。
    antialias=True 時先用低通濾掉 fs_new/2 以上的成分（理想取樣定理的前提）；
    Arduino 沒有抗混疊濾波器，所以預設不濾，才是真實情況。"""
    if antialias:
        fs = fs or measured_fs(t)
        fc = 0.45 * fs_new
        if fc < 0.45 * fs:
            b = firwin(int(4 * fs / fc) | 1, fc, fs=fs)
            y = filtfilt(b, 1.0, y) if len(y) > 3 * len(b) else y
    tn = np.arange(t[0] + phase / fs_new, t[-1], 1.0 / fs_new)
    idx = np.clip(np.searchsorted(t, tn), 1, len(t) - 1)
    idx -= (tn - t[idx - 1]) < (t[idx] - tn)            # 取比較近的那一個
    return t[idx], y[idx]


def refine_peaks(t, z, peaks):
    """拋物線內插：用波峰和左右兩點擬合拋物線，求頂點時間。把時間解析度從 1/fs 提升到格子之間，
    證明「峰值時間只能落在 1/fs 格子上」是偵測方法的限制，不是取樣定理的限制。"""
    pk = peaks[(peaks > 0) & (peaks < len(z) - 1)]
    a, b, c = z[pk - 1], z[pk], z[pk + 1]
    den = a - 2 * b + c
    d = np.where(np.abs(den) > 1e-12, 0.5 * (a - c) / np.where(den == 0, 1, den), 0.0)
    d = np.clip(d, -0.5, 0.5)
    dt = np.diff(t).mean() if len(t) > 1 else 0.0
    return t[pk] + d * dt


def alias_bpm(f_hr, fs):
    """取樣定理預測：頻率 f_HR 被 fs 取樣後出現在 |f_HR − k·fs|（k 取最接近的整數，結果落在 0 ~ fs/2）。"""
    return abs(f_hr - round(f_hr / fs) * fs) * 60


def cmd_rate(args):
    """(A) 取樣率要降到多少，心率估計才開始出錯？和取樣定理的預測比較。
    同一段資料在不同取樣率重新取樣，三種方法估計心率，和原始取樣率的參考值比較。"""
    t, y, fs = synth(lamp=3.0) if args.demo else explore_load_csv(args.csv[0])
    rates = sorted({float(r) for r in (getattr(args, "rates", None) or RATE_SWEEP) if r < fs},
                   reverse=True)
    aa = bool(getattr(args, "antialias", False))
    print(f"原始取樣率 {fs:.2f} Hz（由時間戳算出），長度 {t[-1]:.1f} s")
    ref = explore_analyse(t, y, fs)
    f_hr = ref["bpm_fft"] / 60
    print(f"參考值（原始取樣率）：波峰法 {ref['bpm_peak']:.1f} BPM，FFT {ref['bpm_fft']:.1f} BPM")
    print("\n取樣定理的預測：")
    print(f"  心跳頻帶上限 {BAND[1]:.2f} Hz（200 BPM）→ 任何心率都正確需要 fs > {2*BAND[1]:.2f} Hz")
    print(f"  這段資料的心率基頻 f_HR = {f_hr:.2f} Hz → 只看基頻需要 fs > 2 f_HR = {2*f_hr:.2f} Hz；"
          f"低於它時心率會混疊成 |f_HR − k·fs|")
    print(f"  第 2 諧波 {2*f_hr:.2f} Hz 要不混疊需要 fs > {4*f_hr:.2f} Hz（影響波形形狀與時域波峰法）")
    print("  另外，時域波峰法每一拍的時間只能落在 1/fs 的格子上，每拍 BPM 誤差約 ±BPM²/(60·fs)，"
          "\n  這是時間解析度的限制，和取樣定理無關（拋物線內插可以改善）。")
    print(f"  重新取樣方式：{'先做抗混疊低通濾波（理想情況）' if aa else '直接挑樣本、不做抗混疊濾波（和 Arduino 實際降低取樣率一樣）'}，"
          f"每個取樣率試 {RATE_PHASES} 種起始相位取中位數\n")

    lamp0 = lamp_alias(fs)          # 原始資料裡燈光（120 Hz）已經混疊到的頻率，100 Hz 時 = 20 Hz
    print("  「預測」= 心率混疊後的值；「燈光」= 120 Hz 燈光再被 fs 取樣後混疊到的位置（×60 換成 BPM），"
          "\n  落在 40–200 BPM 內時（標 *）燈光會被當成心跳。")
    hdr = (f"{'fs [Hz]':>8} {'beats':>5} {'波峰法':>7} {'內插':>7} {'FFT':>7} {'預測':>7} {'燈光':>7} "
           f"{'IBI CV':>7} {'誤差 波峰/內插/FFT':>20}  判定 (波峰/FFT)")
    print(hdr)
    rows = []
    for fk in [fs] + rates:
        res = []
        for ph in (np.arange(RATE_PHASES) / RATE_PHASES if fk < fs else [0.0]):
            tk, yk = (t, y) if fk >= fs else resample_at(t, y, fk, ph, aa, fs)
            r = explore_analyse(tk, yk, fk)
            bpm_i = np.nan
            if r["z"] is not None and len(r["peaks"]) >= 3:
                tp = refine_peaks(tk, r["z"], r["peaks"])
                if len(tp) >= 3:
                    bpm_i = 60 / np.diff(tp).mean()
            res.append((r["bpm_peak"], bpm_i, r["bpm_fft"], r["cv"], r["beats"]))
        a = np.array(res, float)
        with np.errstate(all="ignore"):
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                med = np.nanmedian(a, axis=0)
                err = np.nanmax(np.abs(a[:, :3] - ref["bpm_fft"]), axis=0)   # 各相位裡最差的誤差
        pred = alias_bpm(f_hr, fk)
        lamp_bpm = alias_bpm(lamp0, fk) if fk < fs else lamp0 * 60
        lamp_in = BPM_MIN <= lamp_bpm <= BPM_MAX
        ok_peak = bool(err[0] <= ERR_BPM_MAX and med[3] <= IBI_CV_MAX)
        ok_fft = bool(err[2] <= ERR_BPM_MAX)
        rows.append(dict(fs=fk, peak=med[0], interp=med[1], fft=med[2], cv=med[3], beats=med[4],
                         pred=pred, lamp=lamp_bpm, err_peak=err[0], err_interp=err[1], err_fft=err[2],
                         ok_peak=ok_peak, ok_fft=ok_fft))
        f = lambda v, w=7: f"{v:{w}.1f}" if np.isfinite(v) else f"{'--':>{w}}"
        print(f"{fk:8.2f} {f(med[4], 5)} {f(med[0])} {f(med[1])} {f(med[2])} {pred:7.1f} "
              f"{lamp_bpm:6.0f}{'*' if lamp_in else ' '} "
              f"{(f'{med[3]*100:6.1f}%' if np.isfinite(med[3]) else '     --')} "
              f"{f(err[0], 6)}/{f(err[1], 6)}/{f(err[2], 6)}  "
              f"{'OK' if ok_peak else 'NG'}/{'OK' if ok_fft else 'NG'}")

    def first_fail(key):
        """由高往低掃，第一個 NG 的取樣率，以及在它之前最後一個 OK 的取樣率。"""
        prev = None
        for row in rows[1:]:
            if not row[key]:
                return prev, row["fs"]
            prev = row["fs"]
        return prev, None

    print("\n結論：")
    for key, name in (("ok_fft", "FFT 主峰法"), ("ok_peak", "波峰間期法")):
        last_ok, fail = first_fail(key)
        if fail is None:
            print(f"  {name}：測到的取樣率全部 OK（最低 {rows[-1]['fs']:g} Hz）")
        else:
            print(f"  {name}：{last_ok:g} Hz 還 OK，{fail:g} Hz 開始出錯（誤差 > {ERR_BPM_MAX:g} BPM"
                  + ("" if key == "ok_fft" else f" 或 IBI CV > {IBI_CV_MAX*100:.0f}%") + "）")
    print(f"  取樣定理預測：心率本身在 fs < 2 f_HR = {2*f_hr:.2f} Hz 時混疊；"
          f"整個 40–200 BPM 頻帶要 fs > {2*BAND[1]:.2f} Hz 才保證正確。")
    print("  出錯的地方若 FFT 值和「預測」欄接近，就表示錯誤正是混疊造成的，和取樣定理一致。"
          "\n  比 2 f_HR 還高就出錯，通常是：(1) 沒有抗混疊濾波，雜訊或燈光干擾混疊進心跳頻帶"
          "（加 --antialias 比較）；\n  (2) 波峰法的時間只能落在 1/fs 格子上，IBI 變異變大（看「內插」欄有沒有改善）。")

    d = outdir("rate")
    with open(os.path.join(d, "rate_table.csv"), "w", newline="", encoding="utf-8") as fcsv:
        w = csv.DictWriter(fcsv, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    # ---- 圖 1：估計心率 vs 取樣率，疊上取樣定理預測
    fsx = np.array([r["fs"] for r in rows])
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(10, 8), sharex=True)
    fgrid = np.geomspace(min(fsx.min(), 1.5), fs, 600)
    a1.semilogx(fgrid, [alias_bpm(f_hr, f) for f in fgrid], "-", color="0.6", lw=2,
                label="sampling theorem: |f_HR − k·fs|×60")
    a1.semilogx(fsx, [r["peak"] for r in rows], "o-", label="peak interval")
    a1.semilogx(fsx, [r["interp"] for r in rows], "^:", label="peak + parabolic interp.")
    a1.semilogx(fsx, [r["fft"] for r in rows], "s--", label="FFT peak")
    a1.axhline(ref["bpm_fft"], color="g", ls=":", label=f"reference {ref['bpm_fft']:.1f} BPM")
    for a in (a1, a2):
        a.axvline(2 * f_hr, color="r", ls="--", lw=1.2)
        a.axvline(2 * BAND[1], color="m", ls="-.", lw=1.2)
        a.axvspan(fgrid[0], 2 * f_hr, color="r", alpha=0.07)
        a.grid(True, which="both", alpha=0.4)
    a1.text(2 * f_hr, BPM_MAX * 0.97, f" 2·f_HR = {2*f_hr:.2f} Hz", color="r", fontsize=9, va="top")
    a1.text(2 * BAND[1], BPM_MAX * 0.88, f" 2×3.33 = {2*BAND[1]:.2f} Hz", color="m", fontsize=9, va="top")
    a1.set(ylabel="estimated HR [BPM]", ylim=(0, BPM_MAX),
           title=f"(A) HR estimate vs sampling rate ({'with' if aa else 'no'} anti-alias filter, "
                 f"{RATE_PHASES} phases, median)")
    a1.legend(loc="lower right", fontsize=8)
    a2.semilogx(fsx, [r["err_peak"] for r in rows], "o-", label="peak interval")
    a2.semilogx(fsx, [r["err_interp"] for r in rows], "^:", label="peak + interp.")
    a2.semilogx(fsx, [r["err_fft"] for r in rows], "s--", label="FFT peak")
    a2.semilogx(fsx, [r["cv"] * 100 for r in rows], "x-", color="0.4", label="IBI CV [%] (peak)")
    a2.axhline(ERR_BPM_MAX, color="k", ls=":", lw=1, label=f"error limit {ERR_BPM_MAX:g} BPM")
    a2.set(xlabel="sampling rate [Hz]", ylabel="worst |error| [BPM]  /  CV [%]",
           ylim=(0, 50), title="error vs reference (worst of all phases; clipped at 50)")
    a2.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "rate_summary.png"), dpi=120)

    # ---- 圖 2：幾個代表取樣率的波形與頻譜
    picks = [p for p in (fs, 20, 8, 2 * f_hr * 1.15, 2 * f_hr * 0.8) if p <= fs]
    fig, axs = plt.subplots(len(picks), 2, figsize=(13, 2.3 * len(picks)), squeeze=False)
    for fk, (b1, b2) in zip(picks, axs):
        tk, yk = (t, y) if fk >= fs else resample_at(t, y, fk, 0.0, aa, fs)
        r = explore_analyse(tk, yk, fk)
        m = tk < 8
        b1.plot(tk[m], yk[m], ".-" if fk < 30 else "-", ms=4, lw=1)
        ok = np.isfinite(r["bpm_fft"]) and abs(r["bpm_fft"] - ref["bpm_fft"]) <= ERR_BPM_MAX
        b1.set_title(f"fs = {fk:.2f} Hz   peak {r['bpm_peak']:.0f} / FFT {r['bpm_fft']:.0f} BPM "
                     f"(predicted {alias_bpm(f_hr, fk):.0f})", color="black" if ok else "red", fontsize=10)
        f, mag = amp_spectrum_db(yk, fk)
        b2.plot(f, mag, "k-", lw=0.8)
        b2.axvline(f_hr, color="r", ls="--", lw=1, label="true f_HR")
        if alias_bpm(f_hr, fk) / 60 < f_hr - 1e-6:
            b2.axvline(alias_bpm(f_hr, fk) / 60, color="g", ls=":", lw=1.5, label="predicted alias")
        if f_hr < fk / 2:
            b2.legend(loc="upper right", fontsize=7)
        else:
            b2.legend(handles=b2.get_lines()[2:], loc="upper right", fontsize=7)
        b2.set(xlim=(0, min(10, fk / 2)), title=f"spectrum (0 to Nyquist = {fk/2:.2f} Hz)")
        for a in (b1, b2):
            a.grid(True, alpha=0.4)
    axs[-1, 0].set_xlabel("t [s]")
    axs[-1, 1].set_xlabel("f [Hz]")
    fig.tight_layout()
    fig.savefig(os.path.join(d, "rate_waveforms.png"), dpi=120)
    print(f"\n表格 rate_table.csv 與圖已存到 {d}{os.sep}")


# ---------------------------------------------------------------- (B)
def cmd_lamp(args):
    if args.demo:
        t, y, fs = synth(seconds=20, ac=0, drift=2, lamp=6, noise=0.6)
    else:
        t, y, fs = explore_load_csv(args.csv[0])
    f0 = args.flicker
    alias = abs(f0 - round(f0 / fs) * fs)
    f, mag = amp_spectrum_db(y, fs, nfft=1 << 15)
    sel = f > 3                                         # 避開直流與漂移
    f_meas = f[sel][np.argmax(mag[sel])]
    print(f"取樣率 {fs:.3f} Hz，燈光閃爍 {f0:g} Hz（電網頻率的兩倍）")
    print(f"取樣定理預測：|{f0:g} − {round(f0/fs)}×{fs:.2f}| = {alias:.2f} Hz")
    print(f"實測頻譜最強峰（> 3 Hz）：{f_meas:.2f} Hz，相差 {abs(f_meas-alias):.2f} Hz")
    print("若實測峰值偏離預測，常見原因是 Arduino 實際取樣率不是剛好 100 Hz"
          "（混疊頻率對 fs 非常敏感：fs 差 0.1 Hz，混疊頻率就差 0.1 Hz）。")

    d = outdir("lamp")
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 6))
    m = t < 1
    a1.plot(t[m], y[m], ".-", ms=3)
    a1.set(title="Raw ADC (first 1 s), no finger, facing room light", xlabel="t [s]",
           ylabel="ADC")
    a2.plot(f, mag, "k-", lw=0.8)
    a2.axvline(alias, color="r", ls="--", label=f"predicted alias {alias:.2f} Hz")
    a2.plot([f_meas], [mag[sel].max()], "bv", ms=9, label=f"measured peak {f_meas:.2f} Hz")
    a2.set(title=f"Spectrum (fs = {fs:.2f} Hz, lamp {f0:g} Hz)", xlabel="f [Hz]",
           ylabel="|Y| [dB]", xlim=(0, fs / 2))
    a2.legend()
    for a in (a1, a2):
        a.grid(True, alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "lamp_spectrum.png"), dpi=120)
    print(f"圖已存到 {d}{os.sep}")


# ---------------------------------------------------------------- (C)
BITS_SWEEP = (10, 8, 6, 5, 4, 3)


def cmd_bits(args):
    """(C) 量化解析度：10 位元讀值只保留高 N 位 xq = (x >> (10−N)) << (10−N)，
    每個 N 都跑同樣的濾波與心率計算，以 10 位元的結果為基準比較。
    脈搏起伏比 1 個計數還小時，靠的是雜訊的「抖動（dither）」讓脈搏仍出現在平均值裡，會清楚警告。"""
    t, y, fs = synth(ac=getattr(args, "pulse_adc", None) or 10) if args.demo else explore_load_csv(args.csv[0])
    bits = sorted({int(b) for b in (getattr(args, "bits", None) or BITS_SWEEP) if 1 <= b <= 10},
                  reverse=True)
    if 10 not in bits:
        bits = [10] + bits
    y = np.round(y).astype(int)
    ref = explore_analyse(t, y.astype(float), fs)
    if ref["z"] is None:
        raise SystemExit("資料太短，至少要超過 3 倍濾波器長度（約 6 秒）")
    amp = float(np.percentile(ref["z"], 95) - np.percentile(ref["z"], 5))   # 濾波後脈搏峰對峰
    hp = y - filtfilt(firwin(int(fs / 2) | 1, 5.0, fs=fs), 1.0, y.astype(float))
    noise = float(np.std(hp))                                               # 5 Hz 以上的雜訊（抖動）
    peak_ok = bool(np.isfinite(ref["bpm_peak"]) and ref["cv"] <= IBI_CV_MAX)
    ref_ok = peak_ok and abs(ref["bpm_peak"] - ref["bpm_fft"]) <= 2 * 60 / t[-1] + ERR_BPM_MAX
    # 基準心率：波峰法可靠就用波峰法，否則用 FFT（脈搏很小時 FFT 比較耐雜訊）
    ref_bpm = ref["bpm_peak"] if peak_ok else ref["bpm_fft"]

    print(f"取樣率 {fs:.2f} Hz，長度 {t[-1]:.1f} s，原始 ADC 範圍 {y.min()}–{y.max()}")
    print(f"基準（10 位元，量化階 1 ADC）：波峰法 {ref['bpm_peak']:.1f} BPM，FFT {ref['bpm_fft']:.1f} BPM，"
          f"IBI CV {ref['cv']*100:.1f}%")
    print(f"濾波後脈搏峰對峰 A = {amp:.2f} ADC；5 Hz 以上雜訊標準差 σ = {noise:.2f} ADC")
    warns = []
    if amp < 1.0:
        warns.append(f"脈搏峰對峰只有 {amp:.2f} 個計數，比 10 位元的 1 個量化階還小。"
                     "\n     這時看得到脈搏，是因為雜訊讓讀值在相鄰兩格之間跳動（抖動），"
                     "濾波器把它平均回來；\n     雜訊 σ 若小於約 0.5 個計數，抖動不夠，脈搏就會直接消失。"
                     "建議改善感測（遮光、調整按壓、加大 LED 電流或放大電路）。")
    elif amp < MIN_PULSE_ADC:
        warns.append(f"脈搏峰對峰 {amp:.2f} ADC 小於 {MIN_PULSE_ADC:g}，10 位元基準就已經接近量化雜訊。")
    if not ref_ok:
        warns.append(f"10 位元基準本身就不可靠（IBI CV 太大或波峰法與 FFT 不一致），基準改用 FFT {ref_bpm:.1f} BPM；"
                     "\n     下表的「誤差」只能看趨勢，不能當結論。")
    for w in warns:
        print("[警告] " + w)

    print(f"\n基準心率 {ref_bpm:.1f} BPM。比值 = 量化階 / 脈搏峰對峰；> 1 表示一格量化比整個脈搏還大。"
          "量化雜訊 σq = 量化階/√12。")
    print(f"{'bits':>4} {'量化階':>6} {'比值':>6} {'σq':>6} {'階數':>5} {'beats':>5} {'波峰法':>7} {'FFT':>7} "
          f"{'IBI CV':>7} {'誤差 波峰/FFT':>14}  判定 波峰/FFT")
    rows = []
    for nb in bits:
        step = 2 ** (10 - nb)
        yq = (y >> (10 - nb)) << (10 - nb)                  # 只留較高的 nb 個位元
        levels = len(np.unique(yq))
        ratio = step / amp if amp > 0 else np.inf
        if levels <= 1:
            # 整段讀值都落在同一格：信號完全被量化掉，不要讓 FFT 從全零的頻譜挑出假的心率
            r = dict(z=np.zeros_like(y, float), peaks=np.array([], int), beats=0,
                     bpm_peak=np.nan, bpm_fft=np.nan, cv=np.nan)
        else:
            r = explore_analyse(t, yq.astype(float), fs)
            if r["z"] is None or np.std(r["z"]) < 1e-9:
                r.update(bpm_peak=np.nan, bpm_fft=np.nan, cv=np.nan, beats=0,
                         z=np.zeros_like(y, float), peaks=np.array([], int))
        e_pk = abs(r["bpm_peak"] - ref_bpm)
        e_fft = abs(r["bpm_fft"] - ref_bpm)
        ok = bool(np.isfinite(e_pk) and e_pk <= ERR_BPM_MAX and r["cv"] <= IBI_CV_MAX)
        ok_fft = bool(np.isfinite(e_fft) and e_fft <= ERR_BPM_MAX and levels > 2)
        note = ("全部同一格" if levels <= 1 else
                "只剩 2 格，結果靠雜訊跨格，不可信" if levels == 2 else
                "量化階 > 脈搏" if ratio > 1 else "")
        rows.append(dict(bits=nb, step=step, ratio=ratio, sigma_q=step / np.sqrt(12), levels=levels,
                         beats=r["beats"], bpm_peak=r["bpm_peak"], bpm_fft=r["bpm_fft"], cv=r["cv"],
                         err_peak=e_pk, err_fft=e_fft, ok=ok, ok_fft=ok_fft, note=note, yq=yq, z=r["z"],
                         peaks=r["peaks"]))
        f = lambda v, w=7: f"{v:{w}.1f}" if np.isfinite(v) else f"{'--':>{w}}"
        cv_txt = f"{r['cv'] * 100:6.1f}%" if np.isfinite(r["cv"]) else "     --"
        print(f"{nb:4d} {step:6d} {ratio:6.2f} {step/np.sqrt(12):6.2f} {levels:5d} {r['beats']:5d} "
              f"{f(r['bpm_peak'])} {f(r['bpm_fft'])} "
              f"{cv_txt} {f(e_pk, 6)}/{f(e_fft, 6)}  "
              f"{'OK' if ok else 'NG'}/{'OK' if ok_fft else 'NG'} {note}")

    print("\n結論：")
    for key, name in (("ok", "波峰間期法"), ("ok_fft", "FFT 主峰法")):
        if not rows[0][key]:
            print(f"  {name}：連 10 位元都判 NG，問題在感測信號本身（脈搏太小或不穩），不是量化。")
            continue
        fail = next((r["bits"] for r in rows if not r[key]), None)
        if fail is None:
            print(f"  {name}：測到的位元數全部 OK（最少 {rows[-1]['bits']} 位元）。")
        else:
            last = min(r["bits"] for r in rows if r[key] and r["bits"] > fail)
            print(f"  {name}：{last} 位元還 OK，{fail} 位元開始出錯。")
    print("  FFT 只看 10 秒以上的平均週期，比逐拍找波峰更耐量化雜訊；但量化很粗時 FFT 對到的可能是"
          "\n  緩慢漂移跨過量化格的節奏，要對照波形圖確認。")
    print(f"  預期：比值（量化階 / 脈搏）超過約 1，且雜訊 σ = {noise:.2f} 小於量化階的一半時，"
          "抖動不夠，脈搏就會被量化掉；\n  雜訊夠大時，濾波器（等於長時間平均）還能把比量化階小的脈搏救回來。")

    d = outdir("bits")
    with open(os.path.join(d, "bits_table.csv"), "w", newline="", encoding="utf-8") as fcsv:
        keys = [k for k in rows[0] if k not in ("yq", "z", "peaks")]
        w = csv.DictWriter(fcsv, fieldnames=keys)
        w.writeheader()
        w.writerows([{k: r[k] for k in keys} for r in rows])

    # ---- 圖 1：每個位元數的原始波形（量化後）與濾波後波形
    m = t < min(8.0, t[-1])
    fig, axs = plt.subplots(len(rows), 2, figsize=(13, 2.0 * len(rows)), sharex=True, squeeze=False)
    for r, (a1, a2) in zip(rows, axs):
        a1.step(t[m], r["yq"][m], "b-", lw=0.9, where="post")
        a1.set_title(f"{r['bits']} bits: step {r['step']} ADC, step/pulse = {r['ratio']:.2f}, "
                     f"{r['levels']} levels", fontsize=9, color="black" if r["ratio"] <= 1 else "red")
        a2.plot(t[m], r["z"][m], "g-", lw=1)
        pk = r["peaks"][t[r["peaks"]] < t[m][-1]] if len(r["peaks"]) else r["peaks"]
        a2.plot(t[pk], r["z"][pk], "rv", ms=5)
        bp = f"{r['bpm_peak']:.0f}" if np.isfinite(r["bpm_peak"]) else "--"
        bf = f"{r['bpm_fft']:.0f}" if np.isfinite(r["bpm_fft"]) else "--"
        a2.set_title(f"filtered: peak {bp} / FFT {bf} BPM  ({'OK' if r['ok'] else 'NG'})",
                     fontsize=9, color="black" if r["ok"] else "red")
        for a in (a1, a2):
            a.grid(True, alpha=0.4)
    axs[-1, 0].set_xlabel("t [s]")
    axs[-1, 1].set_xlabel("t [s]")
    fig.suptitle(f"(C) quantization: pulse p-p {amp:.2f} ADC, noise sigma {noise:.2f} ADC"
                 + ("   [pulse < 1 count!]" if amp < 1 else ""), color="red" if amp < 1 else "black")
    fig.tight_layout()
    fig.savefig(os.path.join(d, "bits_waveforms.png"), dpi=120)

    # ---- 圖 2：誤差與比值 vs 位元數
    fig, (b1, b2) = plt.subplots(1, 2, figsize=(12, 4))
    nb = [r["bits"] for r in rows]
    b1.plot(nb, [r["err_peak"] for r in rows], "o-", label="peak interval")
    b1.plot(nb, [r["err_fft"] for r in rows], "s--", label="FFT")
    b1.axhline(ERR_BPM_MAX, color="k", ls=":", label=f"limit {ERR_BPM_MAX:g} BPM")
    b1.set(xlabel="bits kept", ylabel="|error| vs 10-bit [BPM]", title="HR error",
           ylim=(0, 50))
    b1.invert_xaxis()
    b1.legend()
    b2.semilogy(nb, [r["ratio"] for r in rows], "o-", label="step / pulse p-p")
    b2.semilogy(nb, [r["step"] / max(noise, 1e-3) for r in rows], "s--", label="step / noise sigma")
    b2.axhline(1, color="r", ls=":", label="ratio = 1")
    b2.set(xlabel="bits kept", ylabel="ratio", title="quantization step vs pulse and noise")
    b2.invert_xaxis()
    b2.legend()
    for a in (b1, b2):
        a.grid(True, which="both", alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "bits_summary.png"), dpi=120)
    print(f"\n表格 bits_table.csv 與圖已存到 {d}{os.sep}")


# ---------------------------------------------------------------- (E)
def cmd_timestamp(args):
    """(E) 時間戳穩定度：比較 Arduino micros()（取樣當下記的時間）和電腦收到這一行的時間
    （time.perf_counter()，CSV 的 pc_time_s 欄）。兩者的相鄰時間差都換成 ms 統計並畫直方圖。"""
    try:
        micros, _, pc = offline_make_demo() if args.demo else offline_load_csv(args.csv[0])
    except (ValueError, KeyError):
        raise SystemExit("CSV 要有 micros 和 pc_time_s 兩欄（本程式自動記錄的 CSV 都有）")
    if len(micros) < 3:
        raise SystemExit("資料太少")
    if np.all(np.isnan(pc)):
        raise SystemExit("這個 CSV 沒有 pc_time_s 欄的資料（舊版程式錄的），請用新版重新錄一次")
    dt_ard = (np.diff(micros) % 2**32) / 1000.0            # micros() 回捲時用 2**32 取餘數
    dt_pc = np.diff(pc) * 1000.0
    bad = (dt_ard <= 0) | (dt_ard > 1000)                  # Arduino 重開機等異常，排除
    if bad.any():
        print(f"[warn] 排除 {bad.sum()} 個異常的 Arduino 時間差（0 或超過 1 秒）")
    dt_ard, dt_pc = dt_ard[~bad], dt_pc[~bad]
    nominal = float(np.median(dt_ard))

    def stats(x):
        return dict(mean=x.mean(), std=x.std(), min=x.min(), max=x.max(),
                    p1=np.percentile(x, 1), p99=np.percentile(x, 99))

    sa, sp = stats(dt_ard), stats(dt_pc)
    dur_a, dur_p = dt_ard.sum() / 1000, dt_pc.sum() / 1000
    print(f"樣本數 {len(micros)}，時間差 {len(dt_ard)} 個；Arduino 記錄長度 {dur_a:.2f} s，"
          f"電腦接收長度 {dur_p:.2f} s")
    print(f"\n{'':16}{'平均':>9}{'標準差':>9}{'最小':>9}{'最大':>9}{'1%':>9}{'99%':>9}   [ms]")
    for name, s in (("Arduino micros", sa), ("電腦 perf_counter", sp)):
        print(f"{name:16}" + "".join(f"{s[k]:9.3f}" for k in ("mean", "std", "min", "max", "p1", "p99")))
    fs_a, fs_p = 1000 / sa["mean"], 1000 / sp["mean"]
    print(f"\n換算取樣率：Arduino {fs_a:.3f} Hz，電腦 {fs_p:.3f} Hz（兩者平均應該幾乎一樣，"
          f"差 {abs(fs_a - fs_p) / fs_a * 100:.3f}%）")
    burst = np.mean(dt_pc < 0.2 * nominal) * 100         # 幾乎同時到達：同一批 USB 封包
    late = np.mean(dt_pc > 2 * nominal) * 100            # 間隔超過 2 倍：中間有延遲
    print(f"電腦端：{burst:.1f}% 的資料和前一筆幾乎同時到達（< {0.2*nominal:.1f} ms，同一批送達），"
          f"{late:.1f}% 的間隔超過 2 倍標稱（{2*nominal:.0f} ms）")
    drift = (dur_p - dur_a) / dur_a * 1e6
    print(f"兩個時鐘的長期差異：{drift:+.0f} ppm（Arduino 石英/陶瓷振盪器和電腦時鐘的頻率誤差）")

    print("\n結論：")
    ratio = sp["std"] / max(sa["std"], 1e-6)
    print(f"  Arduino 時間差標準差 {sa['std']*1000:.1f} µs，電腦接收時間差標準差 {sp['std']:.2f} ms，"
          f"電腦端抖動約大 {ratio:.0f} 倍。")
    print("  Arduino 的 micros() 是在 analogRead 當下記錄，只受程式迴圈與 micros() 4 µs 解析度影響；"
          "\n  電腦收到的時間還多了 USB 轉序列的緩衝（資料一批一批送）、作業系統排程與 Python 執行的延遲，"
          "\n  所以會出現很多「0 ms」和偏大的間隔。兩者的平均值一樣，但單一間隔差很多。")
    print("  因此：取樣率、IBI 與心率都應該用 Arduino 時間戳計算；用電腦接收時間會讓每拍的 IBI 多出"
          f"\n  約 ±{sp['std']:.1f} ms 的誤差（對 IBI ≈ 800 ms 約 {sp['std']/800*100:.1f}%）。")

    d = outdir("timestamp")
    fig, axs = plt.subplots(2, 2, figsize=(13, 7.5))
    for a, x, s, name, c in ((axs[0, 0], dt_ard, sa, "Arduino micros()", "b"),
                             (axs[0, 1], dt_pc, sp, "PC perf_counter()", "r")):
        a.hist(x, bins=80, color=c, alpha=0.85)
        a.axvline(s["mean"], color="k", ls="--", lw=1, label=f"mean {s['mean']:.3f} ms")
        a.set(title=f"{name} interval: mean {s['mean']:.3f}, std {s['std']:.3f} ms\n"
                    f"min {s['min']:.3f}, max {s['max']:.3f} ms",
              xlabel="interval [ms]", ylabel="count")
        a.set_yscale("log")
        a.legend(fontsize=8)
    # 下排：同一個橫軸範圍直接比較，和時間序列
    lo, hi = min(sa["min"], sp["min"]), max(sa["max"], sp["max"])
    bins = np.linspace(lo, hi, 100)
    axs[1, 0].hist(dt_pc, bins=bins, color="r", alpha=0.6, label="PC")
    axs[1, 0].hist(dt_ard, bins=bins, color="b", alpha=0.8, label="Arduino")
    axs[1, 0].set(title="same x-axis: Arduino is a single narrow spike", xlabel="interval [ms]",
                  ylabel="count", yscale="log")
    axs[1, 0].legend()
    n = min(100, len(dt_ard))
    axs[1, 1].plot(dt_pc[:n], "r.-", lw=0.6, ms=3, label="PC")
    axs[1, 1].plot(dt_ard[:n], "b.-", lw=0.8, ms=3, label="Arduino")
    axs[1, 1].set(title=f"first {n} intervals", xlabel="sample index", ylabel="interval [ms]")
    axs[1, 1].legend()
    for a in axs.flat:
        a.grid(True, alpha=0.4)
    fig.suptitle("(E) Timestamp stability: Arduino micros() vs PC receive time")
    fig.tight_layout()
    fig.savefig(os.path.join(d, "timestamp_hist.png"), dpi=120)
    with open(os.path.join(d, "timestamp_stats.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["clock", "mean_ms", "std_ms", "min_ms", "max_ms", "p1_ms", "p99_ms"])
        for name, s in (("arduino_micros", sa), ("pc_perf_counter", sp)):
            w.writerow([name] + [f"{s[k]:.6f}" for k in ("mean", "std", "min", "max", "p1", "p99")])
    print(f"\n圖與 timestamp_stats.csv 已存到 {d}{os.sep}")


# ---------------------------------------------------------------- (D)
def cmd_pressure(args):
    if args.demo:
        cases = [("light", *synth(seconds=30, dc=420, ac=4, noise=1.0, seed=1)),
                 ("medium", *synth(seconds=30, dc=500, ac=12, noise=0.8, seed=2)),
                 ("heavy", *synth(seconds=30, dc=640, ac=3, noise=0.8, seed=3))]
    else:
        labels = args.labels or [os.path.splitext(os.path.basename(p))[0] for p in args.csv]
        cases = [(lab, *explore_load_csv(p)) for lab, p in zip(labels, args.csv)]
    print(f"{'case':>8} {'DC':>7} {'AC p-p':>7} {'AC/DC':>7} {'peak BPM':>9} {'FFT BPM':>8} "
          f"{'IBI CV':>7} {'sat':>5}")
    res = []
    for lab, t, y, fs in cases:
        r = explore_analyse(t, y, fs)
        dc = y.mean()
        ac = np.percentile(r["z"], 95) - np.percentile(r["z"], 5) if r["z"] is not None else 0
        sat = np.mean((y <= 2) | (y >= 1021)) * 100
        res.append((lab, t, y, r, dc, ac, sat))
        print(f"{lab:>8} {dc:7.1f} {ac:7.1f} {ac/dc*100:6.2f}% {r['bpm_peak']:9.1f} "
              f"{r['bpm_fft']:8.1f} {r['cv']*100:6.1f}% {sat:4.1f}%")
    best = max(res, key=lambda x: x[5] if x[6] < 1 else -1)
    print(f"\n脈搏起伏最大且沒有飽和的是「{best[0]}」，建議用這個力道量測。")

    d = outdir("pressure")
    fig = plt.figure(figsize=(12, 3 + 2 * len(res)))
    gs = fig.add_gridspec(len(res) + 1, 3)
    for i, (lab, t, y, r, dc, ac, sat) in enumerate(res):
        a = fig.add_subplot(gs[i, :])
        m = t < 8
        a.plot(t[m], y[m], "b-", lw=0.9)
        a.set_title(f"{lab}: DC {dc:.0f}, AC {ac:.1f} ADC p-p, "
                    f"HR {r['bpm_peak']:.0f} BPM, IBI CV {r['cv']*100:.0f}%", fontsize=10)
        a.grid(True, alpha=0.4)
    names = [x[0] for x in res]
    for j, (vals, title) in enumerate((([x[4] for x in res], "DC level [ADC]"),
                                       ([x[5] for x in res], "AC p-p [ADC]"),
                                       ([x[5] / x[4] * 100 for x in res], "AC/DC [%]"))):
        a = fig.add_subplot(gs[-1, j])
        a.bar(names, vals, color=["#4c9be8", "#59b36b", "#e8964c", "#9b6bd1"][:len(vals)])
        a.set_title(title)
        a.grid(True, axis="y", alpha=0.4)
    fig.tight_layout()
    fig.savefig(os.path.join(d, "pressure_compare.png"), dpi=120)
    print(f"圖已存到 {d}{os.sep}")


# ============================================================================
# 延伸 (8)：Tkinter 主視窗（預設介面）——所有功能同時在一個視窗裡
#   上方：序列埠、開始/停止、記錄 CSV、手機網頁網址、切換到 matplotlib 視窗
#   中間：大字心率、紅綠燈品質指示、警告原因、波峰法 / FFT / 取樣率
#   左邊：六張即時圖（原始、濾波＋心跳、頻譜、頻率響應、z 平面零點、每拍心率）
#   畫圖用 blit：只重畫會動的線，座標軸和靜態圖不重畫，避免卡頓
# ============================================================================
GUI_DEMO = "模擬信號 DEMO"
REFRESH_MS = 150
ANALYSES = [
    ("offline", "離線分析：兩法比較、零點圖、時間戳抖動  (2)(5)(E)"),
    ("rate", "(A) 取樣率與混疊"),
    ("lamp", "(B) 室內燈光干擾（不放手指錄）"),
    ("bits", "(C) 量化解析度"),
    ("pressure", "(D) 按壓力道（選輕、中、重三個檔）"),
    ("timestamp", "(E) 時間戳穩定度：Arduino micros() vs 電腦接收時間"),
]


def serial_port_list():
    try:
        from serial.tools import list_ports as lp
        return [f"{p.device} - {p.description}" for p in lp.comports()]
    except ImportError:
        return []


def run_analysis(kind, files, demo, notch=None, rates=None, antialias=False, bits=None,
                 pulse_adc=None):
    """執行離線分析或探究題，回傳 (文字輸出, 圖檔列表)。"""
    import contextlib
    import glob
    import io
    from argparse import Namespace
    buf = io.StringIO()
    out_dir = "analysis_offline" if kind == "offline" else f"explore_{kind}"
    if kind == "offline":
        a = Namespace(csv=files[0] if files else None, demo=demo, out=out_dir,
                      notch=notch)
        fn = offline_main
    else:
        a = Namespace(csv=files, demo=demo, flicker=120.0, labels=None,
                      rates=rates, antialias=antialias, bits=bits, pulse_adc=pulse_adc)
        fn = dict(rate=cmd_rate, lamp=cmd_lamp, bits=cmd_bits, pressure=cmd_pressure,
                  timestamp=cmd_timestamp)[kind]
    with contextlib.redirect_stdout(buf):
        try:
            fn(a)
        except Exception as exc:
            print(f"\n分析失敗：{exc}")
    plt.close("all")
    return buf.getvalue(), sorted(glob.glob(os.path.join(out_dir, "*.png")))


class App:
    def __init__(self, root, args):
        import tkinter as tk
        from tkinter import ttk
        from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
        from matplotlib.figure import Figure
        self.tk, self.ttk, self.root, self.args = tk, ttk, root, args
        self.session = None
        self.last_r = None
        self.last_labels = None
        root.title("紅外光心率監測（期末專題）")
        root.geometry("1300x880")

        # ---- 上方控制列
        bar = ttk.Frame(root, padding=6)
        bar.pack(side=tk.TOP, fill=tk.X)
        ttk.Label(bar, text="序列埠：").pack(side=tk.LEFT)
        self.port_var = tk.StringVar()
        self.port_box = ttk.Combobox(bar, textvariable=self.port_var, width=30, state="readonly")
        self.port_box.pack(side=tk.LEFT)
        ttk.Button(bar, text="重新整理", command=self.refresh_ports).pack(side=tk.LEFT, padx=4)
        ttk.Label(bar, text="取樣率：").pack(side=tk.LEFT, padx=(8, 0))
        self.fs_var = tk.StringVar(value=f"{FS_NOMINAL:g}")
        self.fs_box = ttk.Combobox(bar, textvariable=self.fs_var, width=6,
                                   values=[str(v) for v in FS_CHOICES])
        self.fs_box.pack(side=tk.LEFT)
        ttk.Label(bar, text="Hz").pack(side=tk.LEFT)
        # 量測中改取樣率：重新開始一次量測（Arduino 會重新開機並套用新的取樣率）
        self.fs_box.bind("<<ComboboxSelected>>", lambda e: self.restart_if_running())
        self.fs_box.bind("<Return>", lambda e: self.restart_if_running())
        self.csv_var = tk.BooleanVar(value=not args.no_csv)
        ttk.Checkbutton(bar, text="記錄 CSV (1)", variable=self.csv_var).pack(side=tk.LEFT, padx=6)
        self.btn = ttk.Button(bar, text="開始", command=self.toggle)
        self.btn.pack(side=tk.LEFT, padx=4)
        ttk.Button(bar, text="切換到 matplotlib 視窗",
                   command=self.switch_to_mpl).pack(side=tk.RIGHT, padx=4)
        self.web_label = ttk.Label(bar, text="", foreground="blue")
        self.web_label.pack(side=tk.RIGHT, padx=10)

        # ---- 心率與品質
        info = ttk.Frame(root, padding=(10, 0))
        info.pack(side=tk.TOP, fill=tk.X)
        self.bpm_label = tk.Label(info, text="-- BPM", font=("Arial", 40, "bold"), width=8)
        self.bpm_label.pack(side=tk.LEFT)
        self.light = tk.Canvas(info, width=36, height=36, highlightthickness=0)
        self.lamp = self.light.create_oval(4, 4, 32, 32, fill="gray")
        self.light.pack(side=tk.LEFT, padx=10)
        self.status = tk.Label(info, text="按「開始」開始量測", font=("Arial", 12),
                               justify=tk.LEFT, anchor="w")
        self.status.pack(side=tk.LEFT, fill=tk.X, expand=True)
        self.detail = tk.Label(info, text="", font=("Arial", 11), fg="gray30")
        self.detail.pack(side=tk.RIGHT)
        self.file_label = tk.Label(root, text="", font=("Arial", 10), fg="gray30", anchor="w")
        self.file_label.pack(side=tk.TOP, fill=tk.X, padx=12)

        # ---- 濾波器截止頻率：Arduino 搖桿（X → 高通、Y → 低通、按下 → 預設）、滑桿或方向鍵都能調
        frow = ttk.Frame(root, padding=(10, 2))
        frow.pack(side=tk.TOP, fill=tk.X)
        self.band = tuple(BAND)                       # 還沒開始量測時也記住，開始時套用
        self.hp_var = tk.DoubleVar(value=self.band[0])
        self.lp_var = tk.DoubleVar(value=self.band[1])
        ttk.Label(frow, text="高通 HP").pack(side=tk.LEFT)
        self.hp_scale = ttk.Scale(frow, from_=HP_RANGE[0], to=HP_RANGE[1], length=200,
                                  variable=self.hp_var, command=lambda v: self.on_scale())
        self.hp_scale.pack(side=tk.LEFT, padx=4)
        ttk.Label(frow, text="低通 LP").pack(side=tk.LEFT, padx=(12, 0))
        self.lp_scale = ttk.Scale(frow, from_=LP_RANGE[0], to=LP_RANGE[1], length=200,
                                  variable=self.lp_var, command=lambda v: self.on_scale())
        self.lp_scale.pack(side=tk.LEFT, padx=4)
        ttk.Button(frow, text="預設 0.67–3.33 Hz", command=self.reset_band).pack(side=tk.LEFT, padx=8)
        self.band_label = tk.Label(frow, text="", font=("Arial", 12, "bold"), fg="darkgreen")
        self.band_label.pack(side=tk.LEFT, padx=8)
        self.joy_label = tk.Label(frow, text="", font=("Arial", 10), fg="gray30")
        self.joy_label.pack(side=tk.LEFT, padx=8)
        self._syncing = False
        # 沒有搖桿時用方向鍵：← → 調高通、↑ ↓ 調低通、Home 回預設
        root.bind("<Left>", lambda e: self.nudge(1 / KEY_STEP, 1))
        root.bind("<Right>", lambda e: self.nudge(KEY_STEP, 1))
        root.bind("<Up>", lambda e: self.nudge(1, KEY_STEP))
        root.bind("<Down>", lambda e: self.nudge(1, 1 / KEY_STEP))
        root.bind("<Home>", lambda e: self.reset_band())
        self.show_band()

        # ---- 左邊：六張即時圖
        with plt.rc_context({"font.size": 8, "axes.titlesize": 9, "legend.fontsize": 7}):
            self.fig = Figure(figsize=(12, 7.4))
            self.ax, self.art = build_figure(design_filter(FS_NOMINAL, self.band), FS_NOMINAL,
                                             self.fig, self.band)
        self.fig_fs = FS_NOMINAL
        self.canvas = FigureCanvasTkAgg(self.fig, master=root)
        widget = self.canvas.get_tk_widget()
        widget.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        # 視窗大小改變（或螢幕縮放比例不同）時重新排版，避免字和圖互相重疊
        # add="+"：保留 matplotlib 自己的縮放處理（它會把畫布影像調成視窗大小），
        # 不加的話視窗放大或螢幕縮放 125%/150% 時，右邊的圖會被截掉
        widget.bind("<Configure>", lambda e: root.after_idle(self.relayout), add="+")
        self.blitter = Blitter(self.canvas, self.fig, self.art)

        # ---- 手機網頁（背景同時執行）
        self.web = None
        if not args.no_web:
            self.web = WebServer(lambda: self.session, args.web_port).start()
            self.web_label.config(text=f"手機網頁：{self.web.url}" if self.web.url
                                  else self.web.error)
        self.cloud = None
        if args.cloud:
            self.cloud = CloudUploader(lambda: self.session, args.cloud, args.cloud_token).start()

        self.refresh_ports()
        root.protocol("WM_DELETE_WINDOW", self.on_close)
        root.after(REFRESH_MS, self.tick)
        if args.demo or args.port or any(not p.startswith(GUI_DEMO) for p in self.port_box["values"]):
            root.after(300, self.toggle)            # 有找到序列埠就自動開始

    def relayout(self):
        # 依視窗寬度固定「邏輯尺寸」約 11 英吋寬，不管螢幕縮放 100% 或 150%，字和圖比例都一樣
        w = self.canvas.get_tk_widget().winfo_width()
        h = self.canvas.get_tk_widget().winfo_height()
        if w < 50 or h < 50:
            return
        dpi = w / 12.0
        self.fig.set_dpi(dpi)
        self.fig.set_size_inches(w / dpi, h / dpi, forward=False)
        try:
            self.fig.tight_layout(pad=0.6, h_pad=0.8, w_pad=0.8)
        except ValueError:
            pass
        self.blitter.update(full=True)

    # ---------------------------------------------------------------- 量測
    def refresh_ports(self):
        ports = serial_port_list() + [GUI_DEMO]
        self.port_box["values"] = ports
        if self.args.demo:
            self.port_var.set(GUI_DEMO)
        elif self.args.port:
            match = [p for p in ports if p.split(" - ")[0].lower() == self.args.port.lower()]
            self.port_var.set(match[0] if match else self.args.port)
        elif self.port_var.get() not in ports:
            arduino = [p for p in ports if any(k in p.lower() for k in ("arduino", "ch340", "usb"))]
            self.port_var.set((arduino or ports)[0])

    def read_fs(self):
        """讀取「取樣率」欄位；不是數字時恢復成目前的值，超出範圍時限制在 FS_MIN–FS_MAX。"""
        try:
            fs = float(self.fs_var.get())
        except ValueError:
            fs = FS_NOMINAL
        fs = set_sample_rate(fs)
        self.fs_var.set(f"{fs:g}")
        return fs

    def restart_if_running(self):
        if self.session:
            self.stop()
            self.toggle()
        else:
            self.read_fs()

    # ---------------------------------------------------------------- 截止頻率
    def show_band(self):
        hp, lp = self.band
        self.band_label.config(text=f"HP {hp:.2f} Hz（{hp * 60:.0f} BPM） / LP {lp:.2f} Hz（{lp * 60:.0f} BPM）")

    def apply_band(self, hp, lp):
        """套用新的截止頻率：量測中交給分析執行緒，沒在量測時只更新圖。"""
        if self.session:
            self.band = self.session.monitor.set_band(hp, lp)
        else:
            self.band = clamp_band((hp, lp), self.fig_fs)
            set_cutoff_marks(self.art, design_filter(self.fig_fs, self.band), self.fig_fs, self.band)
            self.blitter.update(full=True)
        self.sync_scales()

    def sync_scales(self):
        self._syncing = True
        self.hp_var.set(self.band[0])
        self.lp_var.set(self.band[1])
        self._syncing = False
        self.show_band()

    def on_scale(self):
        if not self._syncing:
            self.apply_band(self.hp_var.get(), self.lp_var.get())

    def nudge(self, kh, kl):
        self.apply_band(self.band[0] * kh, self.band[1] * kl)

    def reset_band(self):
        self.apply_band(*BAND)

    def rebuild_figure(self, fs, h=None):
        """取樣率改變：頻率響應、z 平面、頻譜範圍、陷波頻率都跟著重畫。"""
        self.fig.clear()
        self.band = clamp_band(self.band, fs)
        with plt.rc_context({"font.size": 8, "axes.titlesize": 9, "legend.fontsize": 7}):
            self.ax, self.art = build_figure(design_filter(fs, self.band) if h is None else h,
                                             fs, self.fig, self.band)
        self.fig_fs = fs
        self.blitter.set_artists(self.art)
        self.relayout()

    def toggle(self):
        if self.session:
            self.stop()
            return
        fs = self.read_fs()
        if abs(fs - self.fig_fs) > 0.01 * fs:
            self.rebuild_figure(fs)
        choice = self.port_var.get()
        demo = choice == GUI_DEMO
        port = None if demo else choice.split(" - ")[0]
        csv_path = (self.args.csv or default_csv_name()) if self.csv_var.get() else None
        self.args.csv = None                         # 指定檔名只用第一次
        self.session = Session(port=port, demo=demo, csv_path=csv_path, fs=fs)
        self.session.monitor.set_band(*self.band)
        self.session.start()
        self.btn.config(text="停止")
        self.file_label.config(text=f"記錄中：{os.path.abspath(csv_path)}" if csv_path else "")
        self.status.config(text="開啟序列埠中（Arduino 重新開機約 2 秒）...", fg="black")

    def stop(self):
        if self.session:
            self.session.stop()
            if self.session.csv_path:
                self.file_label.config(text=f"已存檔：{os.path.abspath(self.session.csv_path)}")
            self.last_csv = self.session.csv_path
            self.session = None
        self.btn.config(text="開始")
        self.status.config(text="已停止", fg="black")

    def tick(self):
        try:
            self.draw()
        except Exception as exc:
            print(f"[warn] 畫面更新錯誤：{exc}")
        self.root.after(REFRESH_MS, self.tick)

    def draw(self):
        if not self.session:
            return
        if self.session.error:
            from tkinter import messagebox
            err = self.session.error
            self.stop()
            messagebox.showerror("序列埠錯誤", f"{err}\n\n請確認埠號，並關閉 Arduino IDE 的 Serial Monitor。")
            return
        r = self.session.monitor.latest
        if r is self.last_r:                          # 沒有新結果就不重畫
            return
        self.last_r = r
        h_fs = r.get("h_fs")
        if h_fs and abs(h_fs - self.fig_fs) > 0.01 * h_fs:
            # 實際取樣率（時間戳量的）和圖上的不一樣，例如 Arduino 還是舊版 .ino：照實際值重畫
            self.rebuild_figure(h_fs, r["h"])
        band = r.get("band")
        if band and band != self.band:               # 搖桿（Arduino）改了截止頻率
            self.band = band
            self.sync_scales()
        joy = r.get("joy") or {}
        joy_txt = (f"搖桿 X {joy['x']} Y {joy['y']}" + ("（按下）" if joy.get("sw") == 0 else "")
                   if joy.get("connected") else "沒有搖桿資料：用滑桿或方向鍵 ← → ↑ ↓ 調整")
        if self.cloud:
            joy_txt += "　｜　" + self.cloud.status
        if joy_txt != self.joy_label.cget("text"):
            self.joy_label.config(text=joy_txt)
        full = update_figure(self.ax, self.art, r)
        self.blitter.update(full=full)
        bpm, ok, warns, detail = status_text(r)
        labels = (f"{bpm} BPM", ok, "信號良好" if ok else "\n".join(warns[:3]), detail)
        if labels != self.last_labels:               # 文字有變才更新元件
            self.last_labels = labels
            self.bpm_label.config(text=labels[0], fg="red" if ok is False else "black")
            self.light.itemconfig(self.lamp,
                                  fill={True: "limegreen", False: "red"}.get(ok, "gray"))
            self.status.config(text=labels[2],
                               fg={True: "darkgreen", False: "red"}.get(ok, "black"))
            self.detail.config(text=detail)

    # ---------------------------------------------------------------- 切換與結束
    def switch_to_mpl(self):
        import subprocess
        port = self.port_var.get()
        argv = (["--ui", "mpl", "--fs", f"{self.read_fs():g}"]
                + (["--demo"] if port == GUI_DEMO else [port.split(" - ")[0]]))
        if not self.csv_var.get():
            argv.append("--no-csv")
        if self.args.no_web:
            argv.append("--no-web")
        self.on_close()
        subprocess.Popen([sys.executable, os.path.abspath(__file__)] + argv)

    def on_close(self):
        self.stop()
        self.root.destroy()


def tk_main(args):
    try:
        import tkinter as tk
    except ImportError:
        print("[info] 這個 Python 沒有 Tkinter，改用 matplotlib 視窗")
        return mpl_main(args)
    plt.switch_backend("Agg")       # 分析圖只存檔，不另外開 pyplot 視窗
    root = tk.Tk()
    App(root, args)
    root.mainloop()


# ============================================================================
# matplotlib 視窗（可切換）：同樣六張圖＋心率、手機網頁、CSV 同時進行；
# 下方按鈕可分析這次的 CSV，或切回 Tkinter 視窗
# ============================================================================
def mpl_main(args):
    import subprocess
    from matplotlib.widgets import Button
    port = None if args.demo else (args.port or find_port())
    csv_path = None if args.no_csv else (args.csv or default_csv_name())
    session = Session(port=port, demo=args.demo, csv_path=csv_path, fs=args.fs).start()
    if csv_path:
        print(f"CSV 記錄到 {csv_path}")
    if not args.no_web:
        WebServer(lambda: session, args.web_port).start()
    if args.cloud:
        CloudUploader(lambda: session, args.cloud, args.cloud_token).start()

    # 沒有搖桿時用方向鍵調截止頻率：關掉 matplotlib 預設的方向鍵功能（上一頁 / 下一頁）
    for k in ("keymap.back", "keymap.forward", "keymap.home"):
        plt.rcParams[k] = [v for v in plt.rcParams[k] if v not in ("left", "right", "home")]
    fig = plt.figure(figsize=(11.5, 7.6))   # 筆電 1366×768 螢幕也放得下
    ax, art = build_figure(design_filter(FS_NOMINAL), FS_NOMINAL, fig)
    title = fig.suptitle("", fontsize=15, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 0.91))
    fig_fs = [FS_NOMINAL]
    state = dict(switch=False)

    def on_analyse(_):
        if not csv_path:
            print("沒有記錄 CSV（啟動時加了 --no-csv）")
            return
        session.flush_now = True
        time.sleep(0.3)
        text, images = run_analysis("offline", [csv_path], False)
        print(text)
        print("圖：" + "、".join(images))

    def on_switch(_):
        state["switch"] = True
        plt.close(fig)

    b1 = Button(fig.add_axes((0.62, 0.008, 0.17, 0.035)), "Analyze this CSV (offline)")
    b1.on_clicked(on_analyse)
    b2 = Button(fig.add_axes((0.81, 0.008, 0.17, 0.035)), "Switch to Tk GUI")
    b2.on_clicked(on_switch)

    def on_key(event):
        m = session.monitor
        step = {"left": (1 / KEY_STEP, 1), "right": (KEY_STEP, 1),
                "up": (1, KEY_STEP), "down": (1, 1 / KEY_STEP)}.get(event.key)
        if step:
            m.nudge_band(*step)
        elif event.key == "home":
            m.reset_band()
    fig.canvas.mpl_connect("key_press_event", on_key)
    fig.text(0.01, 0.015, "Joystick X: high-pass, Y: low-pass, press: reset  (keys: ← → HP, ↑ ↓ LP, Home)",
             fontsize=8, color="0.3")
    plt.show(block=False)
    print("plotting data...（關閉視窗或按 Ctrl-C 結束）")
    title.set_animated(True)                         # 標題文字每次都變，也用 blit
    art["_title"] = title
    blitter = Blitter(fig.canvas, fig, art)
    fig.canvas.draw()
    last_r = None
    try:
        while plt.fignum_exists(fig.number):
            if session.error:
                print(f"序列埠錯誤：{session.error}")
                break
            r = session.monitor.latest
            if r is last_r:                           # 沒新結果只處理視窗事件
                fig.canvas.flush_events()
                time.sleep(0.03)
                continue
            last_r = r
            h_fs = r.get("h_fs")
            if h_fs and abs(h_fs - fig_fs[0]) > 0.01 * h_fs:
                # 實際取樣率和設定不同（舊版 .ino）：重畫頻率響應、z 平面等靜態圖
                for a in ax.values():
                    a.remove()
                ax, new_art = build_figure(r["h"], h_fs, fig, r.get("band"))
                art.update(new_art)
                fig.tight_layout(rect=(0, 0.05, 1, 0.91))
                blitter.set_artists(art)
                fig_fs[0] = h_fs
            full = update_figure(ax, art, r)
            bpm, ok, warns, detail = status_text(r)
            txt = (f"HR {bpm} BPM   ({detail})" if r.get("ready")
                   else f"Collecting data... {r.get('elapsed', 0):.1f} s")
            if ok is False:
                txt += "\n⚠ " + "; ".join(warns[:2])
            title.set_text(txt)
            title.set_color("red" if ok is False else "black")
            blitter.update(full=full)
            fig.canvas.flush_events()
            time.sleep(0.03)
    except KeyboardInterrupt:
        print("\nexiting")
    finally:
        session.stop()
        if csv_path:
            print(f"已存檔：{csv_path}")
    if state["switch"]:
        argv = (["--ui", "tk", "--fs", f"{FS_NOMINAL:g}"]
                + (["--demo"] if args.demo else ([port] if port else [])))
        subprocess.Popen([sys.executable, os.path.abspath(__file__)] + argv)


# ============================================================================
# 主程式
# ============================================================================
def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("port", nargs="?", help="序列埠，例如 COM4；省略時自動尋找")
    p.add_argument("--demo", action="store_true", help="不接 Arduino，用模擬信號")
    p.add_argument("--ui", choices=("tk", "mpl", "basic"), default="tk",
                   help="介面：tk = Tkinter 主視窗（預設）、mpl = matplotlib 視窗、basic = 必做版簡易視窗")
    p.add_argument("--fs", type=float, default=FS_NOMINAL,
                   help=f"取樣頻率 Hz（{FS_MIN:g}–{FS_MAX:g}），預設 {FS_NOMINAL:g}；"
                        "會送給 Arduino，濾波器與心率計算跟著調整")
    p.add_argument("--no-csv", action="store_true", help="不記錄 CSV")
    p.add_argument("--csv", help="CSV 檔名；預設 record_日期_時間.csv")
    p.add_argument("--no-web", action="store_true", help="不開手機網頁")
    p.add_argument("--web-port", type=int, default=5000, help="手機網頁的埠號，預設 5000")
    p.add_argument("--cloud", default=os.environ.get("HM_CLOUD_URL"),
                   help="雲端伺服器網址（Cloud Run），例如 https://heart-xxxx.a.run.app；也可設環境變數 HM_CLOUD_URL")
    p.add_argument("--cloud-token", default=os.environ.get("HM_CLOUD_TOKEN", ""),
                   help="上傳用密碼，要和雲端的 UPLOAD_TOKEN 一樣；也可設環境變數 HM_CLOUD_TOKEN")
    p.add_argument("--analyze", choices=[k for k, _ in ANALYSES],
                   help="不開視窗，直接分析 CSV（給檔名，或加 --demo）")
    p.add_argument("--files", nargs="*", default=[], help="--analyze 用的 CSV 檔")
    p.add_argument("--notch", type=float, nargs="*", default=None,
                   help="離線分析的陷波頻率 Hz（可給多個），預設依取樣率自動算燈光混疊頻率（100 Hz 時 20）")
    p.add_argument("--rates", type=float, nargs="*", default=None,
                   help="--analyze rate 要測的取樣率 Hz（可給多個，可低於 10），預設 50 到 1.5 Hz 共 22 個")
    p.add_argument("--antialias", action="store_true",
                   help="--analyze rate 降取樣前先做抗混疊低通（理想取樣）；預設不做，和 Arduino 實際一樣")
    p.add_argument("--bits", type=int, nargs="*", default=None,
                   help="--analyze bits 要保留的位元數（可給多個），預設 10 8 6 5 4 3")
    p.add_argument("--pulse-adc", type=float, default=None,
                   help="--analyze bits --demo 模擬的脈搏峰對峰 ADC（預設 10；試 0.8 看小於 1 個計數的情況）")
    args = p.parse_args()
    if not FS_MIN <= args.fs <= FS_MAX:
        p.error(f"--fs 要在 {FS_MIN:g}–{FS_MAX:g} Hz 之間")
    args.fs = set_sample_rate(args.fs)

    if args.analyze:
        if not args.files and not args.demo:
            p.error("--analyze 需要 --files 檔名，或加 --demo")
        text, images = run_analysis(args.analyze, args.files, args.demo, args.notch,
                                    args.rates, args.antialias, args.bits, args.pulse_adc)
        print(text)
        print("圖：" + "、".join(images))
    elif args.ui == "basic":
        basic_main(args)
    elif args.ui == "mpl":
        mpl_main(args)
    else:
        tk_main(args)


if __name__ == "__main__":
    main()
