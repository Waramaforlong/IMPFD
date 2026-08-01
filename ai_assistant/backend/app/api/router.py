"""Aggregate all API routers."""

from fastapi import APIRouter

from app.api import chat, jobs, results

api_router = APIRouter()
api_router.include_router(jobs.router)
api_router.include_router(chat.router)
api_router.include_router(results.router)
