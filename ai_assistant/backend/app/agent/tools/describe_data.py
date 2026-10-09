"""Tool: describe_data — inspect input files before analysis."""

from __future__ import annotations

from langchain.tools import tool


@tool
def describe_data(
    file_path: str,
    file_type: str | None = None,
) -> str:
    """Inspect and describe the content/structure of an input data file.

    Use this tool BEFORE running a pipeline to verify that input files exist,
    have the expected format, and contain appropriate data.

    Args:
        file_path: Absolute path to the file to inspect.
        file_type: Optional hint — 'csv', 'fastq', 'mzml', 'txt'. Auto-detected if omitted.

    Returns:
        A summary of the file's structure: dimensions, column names, sample info.
    """
    import os
    from pathlib import Path

    p = Path(file_path)
    if not p.exists():
        return (
            f"❌ 文件不存在 / File not found: `{file_path}`\n\n"
            "请检查路径是否正确。如果文件在其他位置，请提供完整绝对路径。"
        )

    if p.is_dir():
        # List contents
        contents = list(p.iterdir())
        files = [c for c in contents if c.is_file()]
        dirs = [c for c in contents if c.is_dir()]
        lines = [f"📂 目录 / Directory: `{file_path}`"]
        lines.append(f"- 文件数: {len(files)}, 子目录数: {len(dirs)}")
        if files[:20]:
            lines.append("- 包含文件:")
            for f in sorted(files)[:20]:
                size = f.stat().st_size
                size_str = f"{size:,} B" if size < 1024 else f"{size/1024:.1f} KB" if size < 1024*1024 else f"{size/1024/1024:.1f} MB"
                lines.append(f"  • {f.name} ({size_str})")
            if len(files) > 20:
                lines.append(f"  ... 还有 {len(files) - 20} 个文件")
        return "\n".join(lines)

    # Detect type from extension
    ext = p.suffix.lower()
    detected_type = file_type or {
        ".csv": "csv",
        ".tsv": "csv",
        ".txt": "txt",
        ".fastq": "fastq",
        ".fq": "fastq",
        ".mzml": "mzml",
        ".msp": "msp",
        ".mgf": "mgf",
        ".fa": "fasta",
        ".fasta": "fasta",
        ".gtf": "gtf",
        ".gff": "gff",
        ".nwk": "newick",
    }.get(ext, "unknown")

    size = p.stat().st_size
    size_str = f"{size:,} B"
    if size > 1024 * 1024 * 1024:
        size_str = f"{size/1024/1024/1024:.2f} GB"
    elif size > 1024 * 1024:
        size_str = f"{size/1024/1024:.1f} MB"
    elif size > 1024:
        size_str = f"{size/1024:.1f} KB"

    lines = [f"📄 文件 / File: `{file_path}`"]
    lines.append(f"- 大小 / Size: {size_str}")
    lines.append(f"- 类型 / Type: {detected_type}")

    # For CSV/TSV, peek at structure
    if detected_type == "csv":
        try:
            with open(p) as fh:
                header = fh.readline().rstrip("\n")
                sep = "\t" if "\t" in header else ","
                cols = header.split(sep)
                lines.append(f"- 列数 / Columns: {len(cols)}")
                lines.append(f"- 列名: {', '.join(cols[:15])}")
                if len(cols) > 15:
                    lines.append(f"  ... 还有 {len(cols) - 15} 列")

                # Count rows
                row_count = sum(1 for _ in fh)
                lines.append(f"- 行数 / Rows: {row_count:,}")
        except Exception as e:
            lines.append(f"- ⚠️ 读取失败: {e}")

    elif detected_type == "fastq":
        try:
            with open(p) as fh:
                # FASTQ: each read is 4 lines
                first_lines = [fh.readline().rstrip("\n") for _ in range(4)]
                lines.append(f"- 第一个 read 头: {first_lines[0][:80]}")
                lines.append(f"- 序列长度: {len(first_lines[1])} bp")
                # Estimate total reads
                est_reads = size / (len(first_lines[0]) + len(first_lines[1]) + len(first_lines[2]) + len(first_lines[3]) + 4)
                lines.append(f"- 估计 reads 数: ~{int(est_reads):,}")
        except Exception as e:
            lines.append(f"- ⚠️ 读取失败: {e}")

    elif detected_type == "fasta":
        try:
            with open(p) as fh:
                seq_count = 0
                for line in fh:
                    if line.startswith(">"):
                        seq_count += 1
                    if seq_count >= 100:
                        break
                lines.append(f"- 序列数 (前100行): {seq_count}")
        except Exception as e:
            lines.append(f"- ⚠️ 读取失败: {e}")

    return "\n".join(lines)
