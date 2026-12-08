FROM python:3.13-slim

WORKDIR /app

RUN apt-get update && \
    apt-get install -y curl ca-certificates libstdc++6 && \
    rm -rf /var/lib/apt/lists/*

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY . .

RUN mkdir -p tools results

RUN curl -fL \
    https://github.com/forlilab/AutoDock-Vina/releases/download/v1.2.7/vina_1.2.7_linux_x86_64 \
    -o tools/vina

RUN chmod +x tools/vina && tools/vina --version

EXPOSE 10000

CMD ["sh", "-c", "gunicorn --workers 1 --threads 4 --timeout 660 --bind 0.0.0.0:${PORT:-10000} app:app"]