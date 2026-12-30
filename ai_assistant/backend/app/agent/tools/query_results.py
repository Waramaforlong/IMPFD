"""Tool: query_results — list the result files produced by past pipeline jobs.

This tool returns a *file inventory* (completed jobs, result categories, file
counts) plus summary statistics only. It does NOT read or return data values.
If the user asks for concrete numbers (e.g. "what is the expression of gene X?"),
first locate the relevant file with this tool, then call get_file_content to
read the actual file content.
"""

from __future__ import annotations

from langchain.tools import tool


@tool
def query_results(
    query: str,
    job_id: str | None = None,
    module: str | None = None,
) -> str:
    """List the result files produced by completed pipeline jobs, with summary statistics.

    Use this tool to find out WHICH result files exist for past analyses
    (file names, categories, counts), not when the user wants to RUN a new
    analysis. This tool does NOT return data values (no expression levels,
    metabolite intensities or enrichment values). To answer questions about
    concrete values, locate the file with this tool first, then call
    get_file_content to read the real file content.

    Args:
        query: Natural language hint for context, e.g. "Which files does the
            transcriptome run have?". (Currently not used for content
            filtering; job selection is by job_id/module only.)
        job_id: Optional specific job ID to look up. If omitted, lists the most
            recent completed jobs.
        module: Optional filter: transcriptome, metabolome, integration.

    Returns:
        An inventory of completed jobs and their result files (categories and
        counts), or guidance if no results were found. Never returns the data
        values themselves.
    """
    from sqlalchemy import select

    from app.agent.tools._run_sync import run_async
    from app.database import async_session_factory
    from app.models import Job, Result

    async def _query():
        async with async_session_factory() as session:
            # Find relevant jobs
            stmt = select(Job).where(Job.status == "completed")
            if job_id:
                stmt = stmt.where(Job.id == job_id)
            if module:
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
                categories: dict[str, int] = {}
                for r in results:
                    cat = r.category or "other"
                    categories[cat] = categories.get(cat, 0) + 1
                for cat, count in sorted(categories.items()):
                    lines.append(f"  • {cat}: {count} files")

            lines.append("")
            lines.append("💡 本工具仅列出结果文件清单与统计信息，不返回文件中的具体数值。")
            lines.append("   如需读取某个文件的实际内容，请使用 get_file_content 工具，例如：")
            lines.append('  get_file_content(job_id="xxx", file_path="DE_results/....csv")')

            return "\n".join(lines)

    return run_async(_query)
