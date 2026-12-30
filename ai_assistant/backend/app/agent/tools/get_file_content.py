"""Tool: get_file_content — read the contents of result files."""

from __future__ import annotations

from langchain.tools import tool


@tool
def get_file_content(
    job_id: str,
    file_path: str,
    n_lines: int = 50,
) -> str:
    """Read the content of a result file from a completed pipeline job.

    Use this tool when the user asks about specific results content, e.g.
    "show the top differentially expressed genes" or "what's in the PCA summary?"

    Args:
        job_id: The job ID (UUID) of a completed pipeline run.
        file_path: Relative path to the file within the job's output directory.
            Paths resolving outside the output directory are rejected.
        n_lines: Maximum number of lines to read (default 50). For large files,
            only the first n_lines are returned.

    Returns:
        The file content. For CSV files, formatted as a markdown table.
    """
    from pathlib import Path

    from sqlalchemy import select

    from app.agent.tools._run_sync import run_async
    from app.database import async_session_factory
    from app.models import Job

    async def _read():
        async with async_session_factory() as session:
            stmt = select(Job).where(Job.id == job_id)
            result = await session.execute(stmt)
            job = result.scalar_one_or_none()

            if not job:
                return f"❌ 任务不存在 / Job not found: `{job_id}`"

            if not job.output_dir:
                return f"❌ 任务无输出目录 / Job has no output dir: `{job_id}`"

            full_path = Path(job.output_dir) / file_path

            # 路径包含性校验 / Prevent path traversal:
            # only allow files inside the job's output directory
            # (same pattern as api/results.py:77-81, hardened against
            #  sibling-directory prefix collisions via is_relative_to)
            full_path = full_path.resolve()
            output_dir = Path(job.output_dir).resolve()
            if not full_path.is_relative_to(output_dir):
                return (
                    "❌ 拒绝访问：路径超出任务输出目录 / Access denied: "
                    f"`{file_path}` is outside the job output directory"
                )

            if not full_path.exists():
                # Try to find similar files
                parent = Path(job.output_dir)
                candidates = []
                for f in parent.rglob("*"):
                    if f.is_file() and file_path.lower() in f.name.lower():
                        candidates.append(str(f.relative_to(parent)))
                    if len(candidates) >= 10:
                        break

                msg = f"❌ 文件不存在 / File not found: `{file_path}` in job `{job_id[:8]}...`"
                if candidates:
                    msg += "\n\n📁 类似文件 / Similar files:\n"
                    for c in candidates:
                        msg += f"  • {c}"
                return msg

            ext = full_path.suffix.lower()
            size = full_path.stat().st_size
            size_str = f"{size:,} B" if size < 1024 else f"{size/1024:.1f} KB" if size < 1024*1024 else f"{size/1024/1024:.1f} MB"

            lines = [f"📄 `{file_path}` ({size_str})"]

            try:
                with open(full_path) as fh:
                    if ext == ".csv":
                        # Read as a table
                        header = fh.readline().rstrip("\n")
                        sep = "\t" if "\t" in header else ","
                        cols = header.split(sep)
                        lines.append(f"\n| {' | '.join(cols[:8])} |")
                        lines.append(f"|{'|'.join(['---'] * min(len(cols), 8))}|")

                        for i, row_line in enumerate(fh):
                            if i >= n_lines:
                                break
                            vals = row_line.rstrip("\n").split(sep)
                            lines.append(f"| {' | '.join(vals[:8])} |")

                        remaining = sum(1 for _ in fh)
                        if remaining > 0:
                            lines.append(f"\n... 还有 {remaining} 行未显示 / {remaining} more rows (use get_file_content with larger n_lines)")

                    elif ext in (".log", ".txt"):
                        for i, log_line in enumerate(fh):
                            if i >= n_lines:
                                break
                            lines.append(log_line.rstrip("\n"))
                        remaining = sum(1 for _ in fh)
                        if remaining > 0:
                            lines.append(f"\n... 还有 {remaining} 行 / {remaining} more lines")

                    elif ext == ".html":
                        # Return as-is for HTML
                        content = fh.read(50000)
                        lines.append(f"\n```html\n{content[:5000]}\n```")
                        if len(content) > 5000:
                            lines.append(f"\n... (HTML 太长了，完整文件 {size_str})")

                    else:
                        content = fh.read(5000)
                        lines.append(content)
            except Exception as e:
                lines.append(f"⚠️ 读取失败: {e}")

            return "\n".join(lines)

    return run_async(_read)
