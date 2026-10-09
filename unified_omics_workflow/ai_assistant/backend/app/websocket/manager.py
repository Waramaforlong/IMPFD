"""WebSocket connection manager for real-time job log streaming.

Manages per-job WebSocket groups so clients can subscribe to live
pipeline output as it runs.
"""

from __future__ import annotations

import json
import logging
from typing import Any

from fastapi import WebSocket

logger = logging.getLogger(__name__)


class ConnectionManager:
    """Manages WebSocket connections grouped by job_id."""

    def __init__(self):
        # job_id → set of WebSocket connections
        self._connections: dict[str, set[WebSocket]] = {}

    async def connect(self, websocket: WebSocket, job_id: str):
        """Accept a WebSocket connection and register it for a job."""
        await websocket.accept()
        self._connections.setdefault(job_id, set()).add(websocket)
        logger.info(f"WebSocket connected for job {job_id} (total: {len(self._connections[job_id])})")

    def disconnect(self, websocket: WebSocket, job_id: str):
        """Remove a disconnected WebSocket."""
        if job_id in self._connections:
            self._connections[job_id].discard(websocket)
            if not self._connections[job_id]:
                del self._connections[job_id]
        logger.info(f"WebSocket disconnected for job {job_id}")

    async def broadcast(self, job_id: str, message: dict[str, Any]):
        """Send a JSON message to all WebSocket clients watching a job."""
        if job_id not in self._connections:
            return

        dead: list[WebSocket] = []
        payload = json.dumps(message, ensure_ascii=False)

        for ws in self._connections[job_id]:
            try:
                await ws.send_text(payload)
            except Exception:
                dead.append(ws)

        for ws in dead:
            self.disconnect(ws, job_id)

    async def broadcast_log_line(self, job_id: str, line: str):
        """Send a log_line message."""
        await self.broadcast(job_id, {
            "type": "log_line",
            "data": line,
        })

    async def broadcast_status(self, job_id: str, status: str, progress: float = 0.0, step: str | None = None):
        """Send a status_change message."""
        await self.broadcast(job_id, {
            "type": "status_change",
            "data": status,
            "progress": progress,
            "step": step,
        })

    async def broadcast_file(self, job_id: str, file_path: str, file_type: str):
        """Send a file_generated message."""
        await self.broadcast(job_id, {
            "type": "file_generated",
            "data": {"path": file_path, "type": file_type},
        })

    async def broadcast_complete(self, job_id: str, exit_code: int, output_dir: str):
        """Send a complete message."""
        await self.broadcast(job_id, {
            "type": "complete",
            "data": {"exit_code": exit_code, "output_dir": output_dir},
        })

    async def broadcast_error(self, job_id: str, error: str):
        """Send an error message."""
        await self.broadcast(job_id, {
            "type": "error",
            "data": error,
        })


# Singleton
ws_manager = ConnectionManager()
