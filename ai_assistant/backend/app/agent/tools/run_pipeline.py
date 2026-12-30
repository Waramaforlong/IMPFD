"""Tool: run_pipeline — execute the multi-omics workflow.

This is the most critical tool. It translates the agent's decision into
an actual pipeline job by calling PipelineInterface and dispatching
through Celery.
"""

from __future__ import annotations

from langchain.tools import tool

from app.services.pipeline_interface import PipelineInterface


@tool
def run_pipeline(
    modules: list[str],
    parameters: dict,
) -> str:
    """Execute the multi-omics workflow pipeline with the specified modules and parameters.

    Use this tool when the user wants to RUN an analysis (not just query results).

    Args:
        modules: List of module names to run. Valid options:
            transcriptome, metabolome, integration, comparative-trans,
            comparative-metab, comparative-integ.
        parameters: Dictionary of pipeline parameters. Common keys:
            rna_seq_dir, ref_dir, gene_matrix, raw_dir, metab_input, db_dir,
            sankey_file, metab_engine, output, threads, palette,
            nq_ref, nq_treat, species_config, species_tree, transcriptome_mode,
            gene_families, comparative_mode.

    Returns:
        A string describing what was submitted, including a job_id for tracking.
    """
    import uuid

    pi = PipelineInterface()

    # Validate
    validation: ValidateResult = pi.validate_parameters(modules, parameters)
    if not validation.valid:
        return (
            "❌ 参数验证失败 / Parameter validation failed:\n"
            + "\n".join(f"  • {e}" for e in validation.errors)
        )

    # Show warnings
    warning_text = ""
    if validation.warnings:
        warning_text = (
            "\n⚠️ 注意事项 / Warnings:\n"
            + "\n".join(f"  • {w}" for w in validation.warnings)
            + "\n"
        )

    # Build command for display
    cmd_display, _ = pi.dry_run(modules, parameters)

    # Prepare job (this validates and creates dirs but does NOT launch)
    job_id = str(uuid.uuid4())
    try:
        job = pi.prepare_job(job_id, modules, parameters)
    except ValueError as e:
        return f"❌ 无法创建任务: {e}"

    # Persist the job row so the dashboard / status / results APIs can see it.
    from app.agent.tools._run_sync import run_async

    async def _persist_job():
        from app.database import async_session_factory
        from app.models.job import Job, JobStatus

        async with async_session_factory() as session:
            session.add(Job(
                id=job_id,
                status=JobStatus.pending,
                module=",".join(modules) if modules else None,
                parameters=parameters,
                output_dir=job.output_dir,
            ))
            await session.commit()

    run_async(_persist_job)

    # Dispatch to Celery for async execution (use job_id as Celery task_id)
    from app.tasks.run_pipeline import execute_pipeline_task

    execute_pipeline_task.apply_async(
        kwargs={
            "job_id": job_id,
            "modules": modules,
            "parameters": parameters,
        },
        task_id=job_id,
    )

    # Build response
    module_names = {
        "transcriptome": "转录组 / Transcriptome",
        "metabolome": "代谢组 / Metabolome",
        "integration": "整合分析 / Integration",
        "comparative-trans": "比较转录组 / Comparative Transcriptomics",
        "comparative-metab": "比较代谢组 / Comparative Metabolomics",
        "comparative-integ": "比较整合 / Comparative Integration",
        "spatial-trans": "空间转录组 / Spatial Transcriptomics",
        "epitrans": "表观转录组 / Epitranscriptomics",
        "proteome": "蛋白质组 / Proteomics",
        "integration-3d": "三维多组学交联 / 3D Integration",
        "comparative-association": "比较组学关联 / Comparative Association",
    }
    module_list = "\n".join(
        f"  • {module_names.get(m, m)}" for m in modules
    )

    return f"""✅ 分析任务已提交 / Analysis job submitted successfully!

📋 **任务 ID / Job ID**: `{job_id}`

🔬 **模块 / Modules**:
{module_list}

📂 **输出目录 / Output**: `{job.output_dir}`

⏳ 任务正在后台运行。你可以：
   - 用 "查看任务 {job_id}" 查询进度
   - 去仪表板页面查看实时日志

{warning_text}
💡 分析完成后，你可以用自然语言查询结果，例如：
   - "列出这次分析的结果文件"
   - "读取差异代谢物表格的内容"
   - "有哪些结果文件？"
"""
