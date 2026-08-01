"""Pydantic schemas for Result."""

from datetime import datetime

from pydantic import BaseModel


class ResultResponse(BaseModel):
    id: str
    job_id: str
    file_path: str
    file_type: str
    file_size: int
    category: str | None
    description: str | None
    extra_meta: dict | None
    created_at: datetime | None

    model_config = {"from_attributes": True}
