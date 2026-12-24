# Task C Research Workspace Server
# Uses the shared MCP server with expression data access
FROM python:3.12-slim

WORKDIR /workspace

# Install dependencies for the shared server (including expression tools)
RUN pip install --no-cache-dir \
    "mcp>=1.9,<2" \
    "numpy>=1.24" \
    "scipy>=1.10" \
    "anndata>=0.10" \
    "h5py>=3.8"

# Copy the shared server (requires coordination with Task B session)
# Note: server.py should be staged from workspace/server.py
COPY server.py .
COPY fixtures/ fixtures/
COPY data/ data/

CMD ["python", "server.py"]
