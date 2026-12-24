# Install or copy over any environment dependencies here.
FROM node:22-bookworm-slim

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        curl ca-certificates git python3 && \
    rm -rf /var/lib/apt/lists/*

RUN npm install -g @anthropic-ai/claude-code@2.1.356

RUN apt-get update && \
    apt-get install -y --no-install-recommends python3-numpy && \
    rm -rf /var/lib/apt/lists/*

WORKDIR /app