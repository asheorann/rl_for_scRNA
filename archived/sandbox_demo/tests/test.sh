#!/bin/bash

mkdir -p /logs/verifier

echo "Final counter: $(cat /app/counter.txt)"

if [ "$(cat /app/counter.txt)" = "3" ]; then
    echo 1 > /logs/verifier/reward.txt
else
    echo 0 > /logs/verifier/reward.txt
fi