# -*- coding: utf-8 -*-
"""雲端儀表板（部署在 Google Cloud Run）：

  電腦（heart_monitor.py --cloud 網址 --cloud-token 密碼）──每秒 POST──▶ /api/push
  任何人的手機／電腦 ──▶ /（同一份 dashboard.html，SSE 即時更新）
  網頁上的「請 Gemini 分析」──▶ /api/ai ──▶ Google Gemini API

環境變數：
  UPLOAD_TOKEN    上傳密碼（必填，電腦端 --cloud-token 要一樣，避免別人灌假資料）
  GEMINI_API_KEY  Gemini 金鑰（沒設的話網頁照常，只是 AI 分析關閉）
  GEMINI_MODEL    （選填）預設 gemini-3.6-flash
  PORT            Cloud Run 自動給

資料只放在記憶體：Cloud Run 執行個體休眠後會清空，電腦端繼續上傳就會恢復。
請用 --max-instances 1 部署，所有人才會看到同一份資料。
"""
import hmac
import json
import os
import sys
import threading
import time
from collections import deque

from flask import Flask, Response, jsonify, request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from gemini_ai import GeminiAdvisor  # noqa: E402

PUSH_SEC = 0.5
HISTORY_SEC = 30 * 60           # AI 分析可參考最近 30 分鐘的心率
MAX_BODY = 256 * 1024

app = Flask(__name__)
app.config["MAX_CONTENT_LENGTH"] = MAX_BODY
app.json.ensure_ascii = False
advisor = GeminiAdvisor()
state = dict(latest=None, received=0.0)
history = deque()               # (unix 秒, bpm)
lock = threading.Lock()

with open(os.path.join(ROOT, "dashboard.html"), encoding="utf-8") as f:
    PAGE = f.read()


def current():
    with lock:
        d, t = state["latest"], state["received"]
    if d is None:
        return dict(ready=False, elapsed=0, error="還沒有收到量測電腦的資料（電腦端要加 --cloud 參數）")
    return dict(d, age=round(time.time() - t, 1))


@app.get("/")
def index():
    return PAGE


@app.get("/healthz")
def healthz():
    return jsonify(ok=True, has_data=state["latest"] is not None, ai=advisor.enabled)


@app.post("/api/push")
def push():
    token = os.environ.get("UPLOAD_TOKEN", "")
    given = request.headers.get("X-Upload-Token", "")
    if not token:
        return jsonify(error="伺服器沒有設定 UPLOAD_TOKEN，拒絕上傳"), 403
    if not hmac.compare_digest(token.encode(), given.encode()):
        return jsonify(error="token 錯誤"), 401
    d = request.get_json(silent=True)
    if not isinstance(d, dict):
        return jsonify(error="需要 JSON"), 400
    now = time.time()
    with lock:
        state["latest"], state["received"] = d, now
        if d.get("bpm") is not None:
            history.append((now, float(d["bpm"])))
        while history and history[0][0] < now - HISTORY_SEC:
            history.popleft()
    return jsonify(ok=True)


@app.get("/api/latest")
def latest():
    return jsonify(current())


@app.get("/stream")
def stream():
    def gen():
        end = time.time() + 50 * 60            # Cloud Run 請求最長 60 分鐘，之前先結束讓瀏覽器自動重連
        while time.time() < end:
            yield f"data: {json.dumps(current())}\n\n"
            time.sleep(PUSH_SEC)
    return Response(gen(), mimetype="text/event-stream",
                    headers={"Cache-Control": "no-cache", "X-Accel-Buffering": "no"})


@app.post("/api/ai")
def ai():
    d = current()
    if d.get("error") and not d.get("t"):
        return jsonify(error=d["error"])
    with lock:
        hist = list(history)
    q = (request.get_json(silent=True) or {}).get("question")
    try:
        return jsonify(advisor.analyse(d, hist, question=q))
    except Exception as exc:
        return jsonify(error=str(exc))


if __name__ == "__main__":       # 本機測試：python cloud/app.py
    app.run(host="0.0.0.0", port=int(os.environ.get("PORT", 8080)), threaded=True)
