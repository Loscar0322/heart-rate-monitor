# -*- coding: utf-8 -*-
"""Gemini AI 心率解說：把量測摘要送給 Google Gemini，取回中文解說與一般健康建議。

只用 Python 標準函式庫（urllib），電腦端 heart_monitor.py 與雲端 cloud/app.py 共用。
金鑰從環境變數 GEMINI_API_KEY 讀取，不寫在程式或 repo 裡。
  Windows PowerShell： $env:GEMINI_API_KEY = "你的金鑰"
  Cloud Run：         部署時設定環境變數或 Secret Manager（見 README）
模型可用環境變數 GEMINI_MODEL 換，預設 gemini-3.6-flash；失敗時改用 gemini-3.5-flash-lite。
所有輸出僅作信號處理練習與一般衛教，不做醫療判讀。
"""
import json
import os
import statistics
import threading
import time
import urllib.error
import urllib.request

API_URL = "https://generativelanguage.googleapis.com/v1beta/models/{model}:generateContent"
DEFAULT_MODEL = "gemini-3.6-flash"
FALLBACK_MODEL = "gemini-3.5-flash-lite"
MIN_INTERVAL = 15.0      # 兩次呼叫至少隔幾秒（公開網頁防止被狂按、用光免費額度）


class GeminiError(Exception):
    def __init__(self, msg, code=None):
        super().__init__(msg)
        self.code = code


def summarize(payload, history=None):
    """把儀表板的 JSON（web_payload）整理成給 AI 看的精簡摘要。
    history：[(unix 秒, bpm), ...] 較長時間的心率紀錄（雲端伺服器才有）。"""
    trend = [v for v in (payload.get("trend_bpm") or []) if v is not None]
    s = dict(
        current_bpm=payload.get("bpm"),
        peak_method_bpm=payload.get("bpm_peak"),
        fft_method_bpm=payload.get("bpm_fft"),
        signal_ok=payload.get("ok"),
        warnings=payload.get("warns") or [],
        sample_rate_hz=payload.get("fs"),
        highpass_hz=payload.get("hp"),
        lowpass_hz=payload.get("lp"),
        beats_last_60s=len(trend),
    )
    if len(trend) >= 2:
        ibi = [60.0 / b for b in trend if b > 0]
        s.update(
            bpm_mean_60s=round(statistics.mean(trend), 1),
            bpm_min_60s=round(min(trend), 1),
            bpm_max_60s=round(max(trend), 1),
            bpm_sd_60s=round(statistics.pstdev(trend), 1),
            # RMSSD：相鄰心跳間隔差的均方根，常見的心率變異度（HRV）指標
            rmssd_ms=round(1000 * (statistics.mean(
                [(a - b) ** 2 for a, b in zip(ibi[1:], ibi[:-1])]) ** 0.5), 1)
            if len(ibi) >= 3 else None,
        )
    if history:
        vals = [b for _, b in history]
        span = (history[-1][0] - history[0][0]) / 60
        s.update(history_minutes=round(span, 1), history_bpm_mean=round(statistics.mean(vals), 1),
                 history_bpm_min=round(min(vals), 1), history_bpm_max=round(max(vals), 1))
    return s


def build_prompt(summary, question=None):
    q = f"\n使用者另外問：{question.strip()[:300]}\n" if question and question.strip() else ""
    return f"""你是「信號與系統」課程的助教，同時懂基本健康衛教。下面是學生用 Arduino 紅外光感測器
（PPG，指尖反射式）量到的心率資料摘要，處理流程是 detrend → FIR 帶通（高通 highpass_hz、低通 lowpass_hz，
可用搖桿即時調整）→ filtfilt → 波峰間期法與 FFT 主峰法交叉驗證。

資料（JSON）：
{json.dumps(summary, ensure_ascii=False, indent=1)}
{q}
請用繁體中文、條列、總長 300 字以內回答：
1. 目前心率與信號品質：兩種方法是否一致、警告代表什麼。
2. 濾波器設定：目前高通／低通截止頻率合不合適（心跳基頻約 0.67–3.33 Hz，第二諧波也有用），
   調太高或太低會讓波形或心率出現什麼問題，建議怎麼調。
3. 心率與心率變異的一般性解讀與生活建議（休息時成人約 60–100 BPM）。
4. 最後一行註明：這是課堂練習，不是醫療診斷，身體不適請就醫。
資料不足（例如沒有心率）時，直接說明可能原因與改善量測的方法。"""


def _call(model, prompt, api_key, timeout):
    body = json.dumps({
        "contents": [{"role": "user", "parts": [{"text": prompt}]}],
        "generationConfig": {"maxOutputTokens": 2048},
    }).encode("utf-8")
    req = urllib.request.Request(API_URL.format(model=model), data=body, method="POST",
                                 headers={"Content-Type": "application/json",
                                          "x-goog-api-key": api_key})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            data = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        detail = exc.read().decode("utf-8", errors="ignore")
        try:
            detail = json.loads(detail)["error"]["message"]
        except (ValueError, KeyError, TypeError):
            pass
        raise GeminiError(f"Gemini API {exc.code}：{str(detail)[:300]}", exc.code) from None
    except (urllib.error.URLError, TimeoutError) as exc:
        raise GeminiError(f"連不到 Gemini API：{exc}") from None
    parts = (data.get("candidates") or [{}])[0].get("content", {}).get("parts", [])
    text = "".join(p.get("text", "") for p in parts if not p.get("thought"))
    if not text.strip():
        reason = (data.get("candidates") or [{}])[0].get("finishReason") or data.get("promptFeedback")
        raise GeminiError(f"Gemini 沒有回傳文字（{reason}）")
    return text.strip()


class GeminiAdvisor:
    """包一層：讀金鑰、限制呼叫頻率、模型失敗時改用備用模型。"""

    def __init__(self, api_key=None, model=None, min_interval=MIN_INTERVAL):
        self.api_key = api_key or os.environ.get("GEMINI_API_KEY", "").strip()
        self.model = model or os.environ.get("GEMINI_MODEL", "").strip() or DEFAULT_MODEL
        self.min_interval = min_interval
        self.lock = threading.Lock()
        self.last_time = 0.0
        self.last_result = None

    @property
    def enabled(self):
        return bool(self.api_key)

    def analyse(self, payload, history=None, question=None, timeout=40):
        """回傳 dict(text=..., model=..., summary=..., cached=bool)；錯誤時丟 GeminiError。"""
        if not self.enabled:
            raise GeminiError("沒有設定 GEMINI_API_KEY 環境變數，AI 分析關閉")
        summary = summarize(payload, history)
        with self.lock:
            wait = self.min_interval - (time.time() - self.last_time)
            if wait > 0 and self.last_result and not question:
                return dict(self.last_result, cached=True)
            if wait > 0:
                raise GeminiError(f"請 {wait:.0f} 秒後再試（限制呼叫頻率，保護免費額度）")
            self.last_time = time.time()
        prompt = build_prompt(summary, question)
        models = [self.model] + ([FALLBACK_MODEL] if self.model != FALLBACK_MODEL else [])
        err = None
        for m in models:
            try:
                text = _call(m, prompt, self.api_key, timeout)
                result = dict(text=text, model=m, summary=summary, cached=False,
                              time=time.strftime("%H:%M:%S"))
                self.last_result = result
                return result
            except GeminiError as exc:
                err = exc
                if exc.code not in (404, 429, 500, 503):   # 金鑰錯誤等，換模型也沒用
                    break
        raise err
