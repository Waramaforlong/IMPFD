"""REST endpoints for browsing pipeline results."""

from __future__ import annotations

from fastapi import APIRouter, Depends, HTTPException, Query
from fastapi.responses import FileResponse
from sqlalchemy import select
from sqlalchemy.ext.asyncio import AsyncSession

from app.database import get_db
from app.models import Job, Result

router = APIRouter(prefix="/api/v1/results", tags=["results"])


@router.get("/{job_id}/files")
async def list_result_files(
    job_id: str,
    category: str | None = Query(None, description="Filter by category"),
    db: AsyncSession = Depends(get_db),
):
    """List all result files for a completed job."""
    # Verify job exists
    job_stmt = select(Job).where(Job.id == job_id)
    job_result = await db.execute(job_stmt)
    job = job_result.scalar_one_or_none()
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")

    stmt = select(Result).where(Result.job_id == job_id)
    if category:
        stmt = stmt.where(Result.category == category)
    stmt = stmt.order_by(Result.category, Result.file_path)

    result = await db.execute(stmt)
    results = result.scalars().all()

    # Build a tree structure
    tree: dict[str, list[dict]] = {}
    for r in results:
        cat = r.category or "other"
        tree.setdefault(cat, []).append({
            "id": r.id,
            "file_path": r.file_path,
            "file_type": r.file_type,
            "file_size": r.file_size,
            "description": r.description,
            "extra_meta": r.extra_meta,
        })

    return {
        "job_id": job_id,
        "output_dir": job.output_dir,
        "total_files": len(results),
        "categories": tree,
    }


@router.get("/{job_id}/files/{file_path:path}")
async def get_result_file(
    job_id: str,
    file_path: str,
    download: bool = Query(False),
    db: AsyncSession = Depends(get_db),
):
    """Download or view a specific result file."""
    from pathlib import Path

    job_stmt = select(Job).where(Job.id == job_id)
    job_result = await db.execute(job_stmt)
    job = job_result.scalar_one_or_none()
    if not job or not job.output_dir:
        raise HTTPException(status_code=404, detail="Job not found")

    full_path = Path(job.output_dir) / file_path

    # Prevent path traversal
    full_path = full_path.resolve()
    output_dir = Path(job.output_dir).resolve()
    if not str(full_path).startswith(str(output_dir)):
        raise HTTPException(status_code=403, detail="Path traversal denied")

    if not full_path.exists():
        raise HTTPException(status_code=404, detail="File not found")

    media_type_map = {
        ".png": "image/png",
        ".pdf": "application/pdf",
        ".svg": "image/svg+xml",
        ".csv": "text/csv",
        ".tsv": "text/tab-separated-values",
        ".txt": "text/plain",
        ".log": "text/plain",
        ".html": "text/html",
        ".json": "application/json",
    }
    media_type = media_type_map.get(full_path.suffix.lower(), "application/octet-stream")

    disposition = "attachment" if download else "inline"

    return FileResponse(
        full_path,
        media_type=media_type,
        filename=full_path.name,
        content_disposition_type=disposition,
    )


@router.get("/{job_id}/summary")
async def get_job_summary(
    job_id: str,
    db: AsyncSession = Depends(get_db),
):
    """Get a structured summary of a job's results."""
    job_stmt = select(Job).where(Job.id == job_id)
    job_result = await db.execute(job_stmt)
    job = job_result.scalar_one_or_none()
    if not job:
        raise HTTPException(status_code=404, detail="Job not found")

    result_stmt = select(Result).where(Result.job_id == job_id)
    result = await db.execute(result_stmt)
    results = result.scalars().all()

    return {
        "job_id": job.id,
        "status": job.status.value,
        "module": job.module,
        "created_at": job.created_at.isoformat() if job.created_at else None,
        "completed_at": job.completed_at.isoformat() if job.completed_at else None,
        "output_dir": job.output_dir,
        "total_files": len(results),
        "by_category": {
            cat: len(list(group))
            for cat, group in __import__("itertools").groupby(
                sorted(results, key=lambda r: r.category or "other"),
                key=lambda r: r.category or "other",
            )
        },
    }
