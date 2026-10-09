"""Ollama LLM client wrapper.

Provides a thin layer over the Ollama REST API for model listing,
chat completion (streaming), and model management.
"""

from __future__ import annotations

from typing import AsyncIterator

import httpx

from app.config import settings


class OllamaClient:
    """Async client for Ollama's REST API."""

    def __init__(self, base_url: str | None = None):
        self.base_url = (base_url or settings.ollama_base_url).rstrip("/")

    async def list_models(self) -> list[dict]:
        """List locally available models."""
        async with httpx.AsyncClient(timeout=10) as client:
            resp = await client.get(f"{self.base_url}/api/tags")
            resp.raise_for_status()
            return resp.json().get("models", [])

    async def model_exists(self, model: str) -> bool:
        """Check if a specific model is available."""
        models = await self.list_models()
        names = {m["name"] for m in models}
        # Check exact match and also model:latest convention
        return model in names or f"{model}:latest" in names

    async def pull_model(self, model: str) -> dict:
        """Pull a model from Ollama registry. Returns status."""
        async with httpx.AsyncClient(timeout=300) as client:
            resp = await client.post(
                f"{self.base_url}/api/pull",
                json={"name": model, "stream": False},
            )
            resp.raise_for_status()
            return resp.json()

    async def chat_stream(
        self,
        messages: list[dict],
        model: str | None = None,
        temperature: float = 0.1,
        tools: list[dict] | None = None,
    ) -> AsyncIterator[dict]:
        """Stream a chat completion from Ollama.

        Yields parsed JSON chunks as they arrive.
        """
        model = model or settings.ollama_model
        payload: dict = {
            "model": model,
            "messages": messages,
            "stream": True,
            "options": {"temperature": temperature},
        }
        if tools:
            payload["tools"] = tools

        async with httpx.AsyncClient(timeout=300) as client:
            async with client.stream(
                "POST",
                f"{self.base_url}/api/chat",
                json=payload,
            ) as resp:
                resp.raise_for_status()
                async for line in resp.aiter_lines():
                    if line:
                        import json

                        yield json.loads(line)

    async def chat(
        self,
        messages: list[dict],
        model: str | None = None,
        temperature: float = 0.1,
        tools: list[dict] | None = None,
    ) -> dict:
        """Non-streaming chat completion. Returns the full response."""
        model = model or settings.ollama_model
        payload: dict = {
            "model": model,
            "messages": messages,
            "stream": False,
            "options": {"temperature": temperature},
        }
        if tools:
            payload["tools"] = tools

        async with httpx.AsyncClient(timeout=300) as client:
            resp = await client.post(
                f"{self.base_url}/api/chat",
                json=payload,
            )
            resp.raise_for_status()
            return resp.json()
