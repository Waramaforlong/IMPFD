"""REST endpoints for job management."""

from __future__ import annotations

import uuid
from datetime import datetime

from fastapi import APIRouter, Depends, HTTPException, Query
from sqlalchemy import select, func
from sqlalchemy.ext.asyncio import AsyncSession

from app.database import get_db
from app.models.job import Job, JobStatus
from app.schemas.job import JobCreate, JobResponse, JobStatusResponse

router = APIRouter(prefix="/api/v1/jobs", tags=["jobs"])


@router.post("", response_model=JobResponse, status_code=201)
async def create_job(
    body: JobCreate,
    db: AsyncSession = Depends(get_db),
):
    """Create a new pipeline job and dispatch it to Celery."""
    job = Job(
        id=str(uuid.uuid4()),
        conversation_id=body.conversation_id,
        status=JobStatus.pending,
        module=",".join(body.modules) if body.modules else None,
        parameters=body.parameters,
        user_message=body.user_message,
    )
    db.add(job)
    await db.commit()
    await db.refresh(job)

    # Dispatch to Celery (use job.id as the Celery task_id so we can revoke it later)
    from app.tasks.run_pipeline import execute_pipeline_task

    execute_pipeline_task.apply_async(
        kwargs={
            "job_id": job.id,
            "modules": body.modules,
            "parameters": body.parameters,
        },
        task_id=job.id,
    )

    return job


@router.get("", response_model=list[JobResponse])
async def list_jobs(
    status: str | None = Query(None, description="Filter by status"),
    module: str | None = Query(None, description="Filter by module"),
    limit: int = Query(20, ge=1, le=100),
    offset: int = Query(0, ge=0),
    db: AsyncSession = Depends(get_db),
):
    """List jobs with optional filters."""
    stmt = select(Job).order_by(Job.created_at.desc())

    if status:
        stmt = stmt.where(Job.status == status)
    if module:
        stmt = stmt.where(Job.module.contains(module))

    stmt = stmt.limit(limit).offset(offset)
    result = await db.execute(stmt)
    jobs = result.scalars().all()
    return list(jobs)


@router.get("/{job_id}", response_model=JobResponse)
async def get_job(
    job_id: str,
    db: AsyncSession = Depends(get_db),
):
    """Get a single job by ID."""
    stmt = select(Job).where(Job.id == job_id)
    result = await db.execute(stmt)
    job = result.scalar_one_or_none()
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")
    return job


@router.post("/{job_id}/cancel")
async def cancel_job(
    job_id: str,
    db: AsyncSession = Depends(get_db),
):
    """Cancel a running/pending job."""
    stmt = select(Job).where(Job.id == job_id)
    result = await db.execute(stmt)
    job = result.scalar_one_or_none()
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")

    if job.status not in (JobStatus.pending, JobStatus.running):
        raise HTTPException(status_code=400, detail=f"Cannot cancel job in status '{job.status.value}'")

    # Terminate the Celery task if running
    from app.tasks.run_pipeline import execute_pipeline_task
    from celery.result import AsyncResult

    task = AsyncResult(job_id)
    task.revoke(terminate=True)

    job.status = JobStatus.cancelled
    job.completed_at = datetime.utcnow()
    await db.commit()

    return {"status": "cancelled", "job_id": job_id}


@router.delete("/{job_id}")
async def delete_job(
    job_id: str,
    db: AsyncSession = Depends(get_db),
):
    """Delete a job and its results."""
    stmt = select(Job).where(Job.id == job_id)
    result = await db.execute(stmt)
    job = result.scalar_one_or_none()
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")

    await db.delete(job)
    await db.commit()
    return {"status": "deleted", "job_id": job_id}


@router.get("/{job_id}/logs")
async def get_job_logs(
    job_id: str,
    lines: int = Query(100, ge=1, le=5000),
    db: AsyncSession = Depends(get_db),
):
    """Retrieve the log output of a job."""
    from pathlib import Path

    from app.config import settings

    stmt = select(Job).where(Job.id == job_id)
    result = await db.execute(stmt)
    job = result.scalar_one_or_none()
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")

    log_path = Path(settings.workspace_dir) / "jobs" / job_id / "output.log"
    if not log_path.exists():
        return {"job_id": job_id, "lines": [], "total": 0}

    with open(log_path) as fh:
        all_lines = fh.readlines()

    total = len(all_lines)
    recent = all_lines[-lines:]

    return {
        "job_id": job_id,
        "lines": [l.rstrip("\n") for l in recent],
        "total": total,
    }
