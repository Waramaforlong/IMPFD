#!/bin/sh
set -e

echo "[entrypoint] Pulling Ollama model: ${OLLAMA_MODEL:-qwen2.5:14b}"
# Wait for Ollama to be ready, then pull the model (best-effort)
for i in $(seq 1 30); do
    if curl -s "http://${OLLAMA_HOST:-ollama}:11434/api/tags" >/dev/null 2>&1; then
        curl -s -X POST "http://${OLLAMA_HOST:-ollama}:11434/api/pull" \
            -H "Content-Type: application/json" \
            -d "{\"name\": \"${OLLAMA_MODEL:-qwen2.5:14b}\"}" || true
        break
    fi
    echo "[entrypoint] Waiting for Ollama... ($i/30)"
    sleep 2
done

exec "$@"
