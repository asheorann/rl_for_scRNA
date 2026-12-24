FROM node:22-bookworm-slim

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        curl ca-certificates git python3 python3-pip && \
    rm -rf /var/lib/apt/lists/*

# Python packages for analyzing exported expression data
RUN pip3 install --break-system-packages --no-cache-dir \
    "anndata==0.11.4" \
    "numpy>=1.26,<2.3" \
    "pandas>=2.2,<3" \
    "scipy>=1.13,<1.16" \
    "scikit-learn>=1.5,<1.7"

RUN npm install -g @anthropic-ai/claude-code@2.1.356

WORKDIR /app
