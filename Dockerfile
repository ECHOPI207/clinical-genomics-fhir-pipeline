FROM python:3.12-slim
WORKDIR /app
COPY requirements.txt requirements-dev.txt ./
RUN pip install --no-cache-dir -r requirements.txt -r requirements-dev.txt
COPY . .
RUN pip install --no-cache-dir --no-deps -e .
# Default: rebuild the bundle from the committed snapshots, then run the tests.
CMD ["sh", "-c", "python pipeline.py && python -m pytest"]
