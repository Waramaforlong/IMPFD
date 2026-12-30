"""Celery application configuration."""

from celery import Celery

from app.config import settings

celery_app = Celery(
    "omics_workflow",
    broker=settings.celery_broker_url,
    backend=settings.celery_result_backend,
    broker_connection_retry_on_startup=True,
    # autodiscover_tasks(["app.tasks"]) would look for app.tasks.tasks, which
    # does not exist — the task module must be included explicitly.
    include=["app.tasks.run_pipeline"],
)

celery_app.conf.update(
    task_serializer="json",
    accept_content=["json"],
    result_serializer="json",
    timezone="UTC",
    enable_utc=True,
    task_track_started=True,
    task_acks_late=True,
    worker_prefetch_multiplier=1,  # One task at a time (long-running)
)
