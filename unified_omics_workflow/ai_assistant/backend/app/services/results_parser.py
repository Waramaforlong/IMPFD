"""ResultsParser — scans pipeline output directories and catalogs result files."""
from __future__ import annotations

from pathlib import Path
from typing import Any


class ResultsParser:
    """Scans pipeline output directories and catalogs result files.

    Used by the Celery task in app.tasks.run_pipeline to parse
    pipeline outputs after a successful run_workflow.sh execution.
    """

    EXTENSION_CATEGORIES = {
        ".pdf": "figure",
        ".png": "figure",
        ".jpg": "figure",
        ".svg": "figure",
        ".csv": "table",
        ".tsv": "table",
        ".txt": "text",
        ".log": "log",
        ".html": "report",
        ".json": "data",
    }

    def parse(self, job_id: str, output_dir: str) -> list[dict[str, Any]]:
        """Walk output_dir and return a list of result file descriptors.

        Args:
            job_id: The job identifier.
            output_dir: Root directory of pipeline outputs.

        Returns:
            List of dicts with keys: job_id, file_path, file_type,
            file_size, category, description.
        """
        results: list[dict[str, Any]] = []
        base = Path(output_dir)
        if not base.is_dir():
            return results

        for file_path in sorted(base.rglob("*")):
            if not file_path.is_file():
                continue

            suffix = file_path.suffix.lower()
            category = self.EXTENSION_CATEGORIES.get(suffix, "other")

            try:
                file_size = file_path.stat().st_size
            except OSError:
                file_size = 0

            relative = str(file_path.relative_to(base))
            results.append({
                "job_id": job_id,
                "file_path": relative,
                "file_type": suffix.lstrip("."),
                "file_size": file_size,
                "category": category,
                "description": self._describe(file_path, category),
            })

        return results

    def _describe(self, path: Path, category: str) -> str | None:
        """Generate a human-readable description from the filename."""
        stem = path.stem.replace("_", " ").replace("-", " ")
        return f"{category.capitalize()}: {stem}"
