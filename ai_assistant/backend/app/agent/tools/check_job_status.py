"""Tool: check_job_status — check the status of a running or completed job."""

from __future__ import annotations

from langchain.tools import tool


@tool
def check_job_status(job_id: str) -> str:
    """Check the current status and progress of a pipeline job.

    Use this tool when the user asks about job progress, e.g. "how is my analysis going?"
    or "is job xxx finished yet?"

    Args:
        job_id: The job ID (UUID) to check.

    Returns:
        Current status, progress info, and recent log lines if running.
    """
    from pathlib import Path

    from sqlalchemy import select

    from app.agent.tools._run_sync import run_async
    from app.config import settings
    from app.database import async_session_factory
    from app.models import Job, Result

    async def _check():
        async with async_session_factory() as session:
            stmt = select(Job).where(Job.id == job_id)
            result = await session.execute(stmt)
            job = result.scalar_one_or_none()

            if not job:
                return f"❌ 任务不存在 / Job not found: `{job_id}`"

            status_emoji = {
                "pending": "⏳",
                "running": "🔄",
                "completed": "✅",
                "failed": "❌",
                "cancelled": "🚫",
            }
            emoji = status_emoji.get(job.status, "❓")

            lines = [
                f"{emoji} 任务状态 / Job Status: **{job.status.upper()}**",
                f"📋 任务 ID: `{job.id}`",
                f"🔬 模块: `{job.module or 'multi'}`",
                f"📅 创建: {job.created_at.strftime('%Y-%m-%d %H:%M:%S') if job.created_at else 'N/A'}",
            ]

            if job.started_at:
                lines.append(f"⏱ 开始: {job.started_at.strftime('%Y-%m-%d %H:%M:%S')}")
            if job.completed_at and job.started_at:
                duration = job.completed_at - job.started_at
                hours = int(duration.total_seconds() // 3600)
                minutes = int((duration.total_seconds() % 3600) // 60)
                lines.append(f"⏱ 耗时: {hours}h {minutes}m")

            if job.status == "running":
                workspace = Path(settings.workspace_dir)
                log_path = workspace / "jobs" / job_id / "output.log"
                if log_path.exists():
                    try:
                        with open(log_path) as fh:
                            # Get last 15 lines
                            all_lines = fh.readlines()
                            recent = all_lines[-15:]
                            if recent:
                                lines.append("\n📜 最近日志 / Recent log:")
                                lines.append("```")
                                for log_line in recent:
                                    lines.append(log_line.rstrip("\n"))
                                lines.append("```")
                    except Exception:
                        pass

            if job.status == "completed":
                # Count result files
                result_stmt = select(Result).where(Result.job_id == job_id)
                results = await session.execute(result_stmt)
                result_list = results.scalars().all()

                if result_list:
                    cat_counts: dict[str, int] = {}
                    for r in result_list:
                        cat = r.category or "other"
                        cat_counts[cat] = cat_counts.get(cat, 0) + 1
                    lines.append(f"\n📁 结果文件 / Results: {len(result_list)} files")
                    for cat, count in sorted(cat_counts.items()):
                        lines.append(f"  • {cat}: {count}")

                if job.output_dir:
                    lines.append(f"\n📂 输出目录: `{job.output_dir}`")

            if job.status == "failed":
                lines.append(f"\n💥 错误信息:\n```\n{job.error_message or 'No error details'}\n```")
                lines.append("\n建议: 检查日志文件中的错误信息，确认输入数据格式正确，然后重新提交任务。")

            if job.user_message:
                lines.append(f"\n💬 原始请求: {job.user_message}")

            return "\n".join(lines)

    return run_async(_check)
