FROM python:3.12-slim

WORKDIR /workspace

RUN pip install --no-cache-dir \
    "mcp>=1.9,<2" \
    "anndata==0.11.4" \
    "numpy>=1.26,<2.3" \
    "pandas>=2.2,<3" \
    "scipy>=1.13,<1.16"

COPY server.py .
COPY fixtures/ fixtures/

ENV RESEARCH_FIXTURE=task_c.json
ENV EXPRESSION_DATASET=/workspace/fixtures/expression_data.h5ad

CMD ["python", "server.py"]
