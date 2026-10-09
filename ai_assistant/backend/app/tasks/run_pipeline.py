"""
Celery async task that wraps the execution of run_workflow.sh.

This task:
  1. Takes job parameters from the API layer
  2. Launches run_workflow.sh via PipelineInterface
  3. Streams stdout line-by-line to the WebSocket manager
  4. Updates the job status in the database
  5. On completion, parses results and catalogs them
"""

from __future__ import annotations

import asyncio
import logging
from datetime import datetime
from pathlib import Path

from app.celery_app import celery_app
from app.config import settings

logger = logging.getLogger(__name__)


@celery_app.task(bind=True, max_retries=1, default_retry_delay=30)
def execute_pipeline_task(self, job_id: str, modules: list[str], parameters: dict):
    """Execute the pipeline asynchronously via run_workflow.sh.

    Runs synchronously within the Celery worker (line-by-line log streaming
    happens through the database, polled by WebSocket clients).
    """
    from app.services.pipeline_interface import PipelineInterface
    from app.services.results_parser import ResultsParser
    from app.websocket.manager import ws_manager

    # ── Import async helpers ───────────────────────────────────────────
    import asyncio as _asyncio

    async def _update_job_status(status: str, **kwargs):
        from sqlalchemy import select

        from app.database import async_session_factory
        from app.models.job import Job

        async with async_session_factory() as session:
            stmt = select(Job).where(Job.id == job_id)
            result = await session.execute(stmt)
            job = result.scalar_one_or_none()
            if job:
                job.status = status
                for k, v in kwargs.items():
                    setattr(job, k, v)
                await session.commit()

    async def _append_log(line: str):
        """Write a log line to the job's log file."""
        log_dir = Path(settings.workspace_dir) / "jobs" / job_id
        log_dir.mkdir(parents=True, exist_ok=True)
        log_path = log_dir / "output.log"
        with open(log_path, "a") as fh:
            fh.write(line + "\n")

    async def _broadcast(msg: dict):
        try:
            await ws_manager.broadcast(job_id, msg)
        except Exception:
            pass  # WebSocket failures shouldn't crash the pipeline

    # ── Run everything inside an async loop ────────────────────────────
    async def _run():
        pi = PipelineInterface()
        parser = ResultsParser()

        # Mark job as running
        await _update_job_status("running", started_at=datetime.utcnow())

        try:
            # Prepare and launch
            job = pi.prepare_job(job_id, modules, parameters)

            # Build a stream-friendly command wrapper
            import subprocess

            log_fh = open(job.log_path, "w", buffering=1)

            proc = subprocess.Popen(
                job.cmd,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                bufsize=1,
                universal_newlines=True,
                cwd=str(pi.workflow_root),
            )

            # Stream lines
            detected_files: set[str] = set()
            for line in iter(proc.stdout.readline, ""):
                line = line.rstrip("\n")
                if not line:
                    continue

                # Write to log
                log_fh.write(line + "\n")
                log_fh.flush()

                # Store in DB for polling
                await _append_log(line)

                # Broadcast via WebSocket
                await _broadcast({"type": "log_line", "data": line})

                # Detect file generation from log patterns
                for ext in (".pdf", ".png", ".svg", ".csv", ".html"):
                    if ext in line and "→" in line:
                        # Extract file path from log line
                        parts = line.split()
                        for p in parts:
                            if p.endswith(ext) and p not in detected_files:
                                detected_files.add(p)
                                await _broadcast({
                                    "type": "file_generated",
                                    "data": {"path": p, "type": ext.lstrip(".")},
                                })

            proc.wait()
            log_fh.close()

            exit_code = proc.returncode

            if exit_code == 0:
                # Parse results
                result_files = parser.parse(job_id, job.output_dir)

                # Save results to DB
                from app.database import async_session_factory
                from app.models.result import Result

                async with async_session_factory() as session:
                    for rf in result_files:
                        session.add(Result(**rf))
                    await session.commit()

                await _update_job_status(
                    "completed",
                    exit_code=0,
                    completed_at=datetime.utcnow(),
                )
                await _broadcast({
                    "type": "complete",
                    "data": {"exit_code": 0, "output_dir": job.output_dir},
                })
            else:
                # Read last 20 lines of log for error context
                error_context = ""
                try:
                    with open(job.log_path) as fh:
                        lines = fh.readlines()
                        error_context = "".join(lines[-20:])
                except Exception:
                    pass

                await _update_job_status(
                    "failed",
                    exit_code=exit_code,
                    error_message=error_context,
                    completed_at=datetime.utcnow(),
                )
                await _broadcast({
                    "type": "error",
                    "data": f"Pipeline exited with code {exit_code}",
                })

        except Exception as e:
            logger.exception(f"Pipeline execution failed for job {job_id}")
            await _update_job_status(
                "failed",
                error_message=str(e),
                completed_at=datetime.utcnow(),
            )
            await _broadcast({"type": "error", "data": str(e)})
            raise

    _asyncio.run(_run())
