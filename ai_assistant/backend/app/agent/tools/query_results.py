"""Tool: query_results — query pipeline results semantically.

Searches across past job results to answer natural language questions
about gene expression, metabolites, pathways, etc.
"""

from __future__ import annotations

from langchain.tools import tool


@tool
def query_results(
    query: str,
    job_id: str | None = None,
    module: str | None = None,
) -> str:
    """Query past pipeline results to answer specific questions.

    Use this tool when the user asks ABOUT results (e.g., expression levels,
    metabolite identities, pathway enrichment), not when they want to RUN
    a new analysis.

    Args:
        query: Natural language question, e.g. "What is the expression of gene X?"
            or "Show differential metabolites in stage C".
        job_id: Optional specific job ID to query. If omitted, searches all jobs.
        module: Optional filter: transcriptome, metabolome, integration.

    Returns:
        Structured answer based on found results, or guidance if no results found.
    """
    import asyncio

    from sqlalchemy import select

    from app.database import async_session_factory
    from app.models import Job, Result

    async def _query():
        async with async_session_factory() as session:
            # Find relevant jobs
            stmt = select(Job).where(Job.status == "completed")
            if job_id:
                stmt = stmt.where(Job.id == job_id)            if module:
                stmt = stmt.where(Job.module == module)
            stmt = stmt.order_by(Job.completed_at.desc()).limit(10)

            jobs_result = await session.execute(stmt)
            jobs = jobs_result.scalars().all()

            if not jobs:
                return (
                    "📭 未找到相关分析结果。\n\n"
                    "No completed analysis results found. Suggestions:\n"
                    "  1. 先运行分析: 说 '运行转录组分析' 来启动管道\n"
                    "  2. 如果已经运行过, 检查任务是否完成: 说 '查看任务状态'\n"
                )

            # Search results for matching files
            job_ids = [j.id for j in jobs]
            result_stmt = (
                select(Result)
                .where(Result.job_id.in_(job_ids))
                .where(
                    Result.file_type.in_(["csv", "html", "log"])
                )
                .limit(50)
            )
            results_result = await session.execute(result_stmt)
            results = results_result.scalars().all()

            # Build a summary of what's available
            lines = [
                f"📊 找到 {len(jobs)} 个已完成分析任务 / Found {len(jobs)} completed jobs:",
                "",
            ]
            for job in jobs[:5]:
                module_name = job.module or "multi-module"
                lines.append(
                    f"  • `{job.id[:8]}...` — {module_name} — "
                    f"{job.completed_at.strftime('%Y-%m-%d %H:%M') if job.completed_at else 'unknown'}"
                )

            if results:
                lines.append("")
                lines.append(f"📁 找到 {len(results)} 个结果文件 / Found {len(results)} result files")
                # Group by category
                categories: dict[str, int] = {}                for r in results:
                    cat = r.category or "other"
                    categories[cat] = categories.get(cat, 0) + 1
                for cat, count in sorted(categories.items()):
                    lines.append(f"  • {cat}: {count} files")

            lines.append("")
            lines.append("💡 要查看具体结果内容，告诉我你想看哪个文件，例如：")
            lines.append('  "展示任务 xxx 的差异表达结果"')
            lines.append('  "显示 PCA 图"')

            return "\n".join(lines)

    return asyncio.run(_query())
