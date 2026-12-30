"""Run an async coroutine factory from synchronous tool code.

LangChain tools are invoked via tool.invoke() inside the FastAPI event loop
(uvloop). In that context asyncio.run() raises "this event loop is already
running"; running the coroutine on a worker thread with its own loop avoids
that. When no loop is running in the current thread (CLI, tests, Celery sync
tasks), asyncio.run() is used directly.
"""

from __future__ import annotations

import asyncio
import threading
from typing import Any, Callable, Coroutine


def run_async(factory: Callable[[], Coroutine[Any, Any, Any]]) -> Any:
    try:
        asyncio.get_running_loop()
    except RuntimeError:
        return asyncio.run(factory())

    box: dict[str, Any] = {}

    def _target() -> None:
        loop = asyncio.new_event_loop()
        try:
            box["result"] = loop.run_until_complete(factory())
        except BaseException as exc:  # re-raised in the calling thread
            box["error"] = exc
        finally:
            loop.close()

    thread = threading.Thread(target=_target)
    thread.start()
    thread.join()
    if "error" in box:
        raise box["error"]
    return box["result"]
