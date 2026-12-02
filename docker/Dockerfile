FROM python:3.12-slim

LABEL org.opencontainers.image.title="omiweave" \
      org.opencontainers.image.source="https://github.com/YiannisGal/omiweave"

RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
WORKDIR /opt/omiweave
COPY pyproject.toml README.md ./
COPY src ./src
RUN pip install --no-cache-dir ".[app,mofa]"

EXPOSE 8501
CMD ["omiweave", "--help"]
