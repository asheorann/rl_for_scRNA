FROM python:3.12-slim

WORKDIR /app

RUN pip install --no-cache-dir "scipy>=1.13,<1.16"

COPY test.sh grader.py expected.json initial_state.json /tests/

RUN chmod +x /tests/test.sh
