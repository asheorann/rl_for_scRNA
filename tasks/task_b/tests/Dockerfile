FROM python:3.12-slim

WORKDIR /app

COPY test.sh grader.py expected.json initial_state.json /tests/

RUN chmod +x /tests/test.sh
