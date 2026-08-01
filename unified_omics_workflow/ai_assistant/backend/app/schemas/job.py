"""Pydantic schemas for Job CRUD."""

from datetime import datetime

from pydantic import BaseModel


class JobCreate(BaseModel):
    """Request body to create a new pipeline job."""

    conversation_id: str | None = None
    modules: list[str] = []
    parameters: dict = {}
    user_message: str | None = None


class JobResponse(BaseModel):
    """Response body for a job."""

    id: str
    conversation_id: str | None
    status: str
    module: str | None
    parameters: dict | None
    output_dir: str | None
    exit_code: int | None
    error_message: str | None
    user_message: str | None
    created_at: datetime | None
    started_at: datetime | None
    completed_at: datetime | None

    model_config = {"from_attributes": True}


class JobStatusResponse(BaseModel):
    """Lightweight status-only response."""

    id: str
    status: str
    module: str | None
    progress: float = 0.0
    current_step: str | None = None
