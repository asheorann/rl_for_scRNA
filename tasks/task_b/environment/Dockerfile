# Install or copy over any environment dependencies here.
FROM node:22-bookworm-slim

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        curl ca-certificates git python3 python3-pip && \
    rm -rf /var/lib/apt/lists/*

# Install Python packages for expression data analysis
RUN pip3 install --break-system-packages --no-cache-dir \
    anndata \
    scipy \
    numpy \
    pandas

RUN npm install -g @anthropic-ai/claude-code@2.1.356

WORKDIR /app
