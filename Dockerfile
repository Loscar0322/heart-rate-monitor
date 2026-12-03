# Google Cloud Run 用：只放雲端儀表板（cloud/app.py）＋ dashboard.html ＋ gemini_ai.py
FROM python:3.12-slim
ENV PYTHONUNBUFFERED=1
WORKDIR /app
COPY cloud/requirements.txt cloud/requirements.txt
RUN pip install --no-cache-dir -r cloud/requirements.txt
COPY dashboard.html gemini_ai.py ./
COPY cloud/ cloud/
# 一個 worker（資料放記憶體，要共用）＋ 多執行緒（每個打開網頁的人佔一條 SSE 連線）
CMD exec gunicorn --bind :$PORT --workers 1 --threads 32 --timeout 0 cloud.app:app
