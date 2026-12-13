# docker build -t phytoprofiler .
# docker run -p 8501:8501 -v "$PWD/projects:/app/projects" -v "$PWD/cache:/app/cache" \
#   -v "$PWD/security:/app/security" -v "$PWD/.streamlit/secrets.toml:/app/.streamlit/secrets.toml:ro" phytoprofiler
FROM python:3.11-slim
RUN useradd -m appuser
WORKDIR /app
RUN apt-get update && apt-get install -y --no-install-recommends libxrender1 libxext6 && rm -rf /var/lib/apt/lists/*
COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt
COPY --chown=appuser:appuser . .
RUN mkdir -p projects cache security outputs && chown -R appuser:appuser /app
EXPOSE 8501
USER appuser
CMD ["streamlit", "run", "app.py", "--server.address=0.0.0.0", "--server.port=8501"]
