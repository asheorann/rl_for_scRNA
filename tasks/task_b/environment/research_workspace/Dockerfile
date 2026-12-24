FROM python:3.12-slim

WORKDIR /workspace

# Install MCP server and scientific packages
RUN pip install --no-cache-dir \
    "mcp>=1.9,<2" \
    anndata \
    scipy \
    numpy \
    h5py

COPY server.py .
COPY fixtures/ fixtures/

# Set environment variables for the expression data
ENV RESEARCH_FIXTURE=task_b.json
ENV EXPRESSION_DATASET=/workspace/fixtures/expression_data.h5ad

CMD ["python", "server.py"]
