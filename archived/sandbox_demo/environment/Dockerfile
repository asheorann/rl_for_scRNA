FROM node:22-bookworm-slim

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        curl ca-certificates git && \
    rm -rf /var/lib/apt/lists/*

RUN npm install -g @anthropic-ai/claude-code \
    && claude --version
# Install or copy over any environment dependencies here.
COPY counter /usr/local/bin/counter

RUN chmod +x /usr/local/bin/counter && \
    mkdir -p /app && \
    echo 0 > /app/counter.txt

WORKDIR /app