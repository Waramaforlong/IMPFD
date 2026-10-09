"""FastAPI application entry point."""

from contextlib import asynccontextmanager

import nest_asyncio
from fastapi import FastAPI, WebSocket, WebSocketDisconnect
from fastapi.middleware.cors import CORSMiddleware

from app.api.router import api_router
from app.config import settings
from app.database import init_db
from app.websocket.manager import ws_manager

# Patch the event loop so sync LangChain tools can safely call asyncio.run()
# from within a running FastAPI event loop.
nest_asyncio.apply()


@asynccontextmanager
async def lifespan(app: FastAPI):
    """Startup/shutdown events."""
    await init_db()
    yield


app = FastAPI(
    title="Unified Fungal Multi-Omics Workflow — AI Assistant",
    version="0.1.0",
    description="AI-powered assistant for automated multi-omics analysis of fungal development",
    lifespan=lifespan,
)

# CORS — allow web frontend from any origin in dev
app.add_middleware(
    CORSMiddleware,
    allow_origins=settings.cors_origins,
    allow_credentials=True,
    allow_methods=["*"],
    allow_headers=["*"],
)

# REST API
app.include_router(api_router)


# ── WebSocket endpoint ─────────────────────────────────────────────────────

@app.websocket("/api/v1/ws/jobs/{job_id}")
async def websocket_job(websocket: WebSocket, job_id: str):
    """WebSocket endpoint for real-time job log streaming."""
    await ws_manager.connect(websocket, job_id)
    try:
        while True:
            # Keep the connection alive; clients send pings
            data = await websocket.receive_text()
            if data == "ping":
                await websocket.send_text('{"type":"pong"}')
    except WebSocketDisconnect:
        ws_manager.disconnect(websocket, job_id)
    except Exception:
        ws_manager.disconnect(websocket, job_id)


# ── Health / info ──────────────────────────────────────────────────────────

@app.get("/api/v1/system/status")
async def system_status():
    """System health and status."""
    from app.agent.llm_client import OllamaClient

    # Check Ollama
    ollama_ok = False
    try:
        client = OllamaClient()
        models = await client.list_models()
        ollama_ok = len(models) > 0
    except Exception:
        models = []

    return {
        "status": "ok",
        "ollama": {
            "available": ollama_ok,
            "models": [m.get("name") for m in models],
        },
        "version": "0.1.0",
    }


@app.get("/api/v1/system/models")
async def list_models():
    """List available Ollama models."""
    from app.agent.llm_client import OllamaClient

    client = OllamaClient()
    models = await client.list_models()
    return {"models": [m.get("name") for m in models]}


@app.get("/api/v1/pipeline/modules")
async def pipeline_modules():
    """List pipeline modules and their descriptions."""
    from app.services.pipeline_interface import PipelineInterface

    pi = PipelineInterface()
    return pi.list_available_modules()
