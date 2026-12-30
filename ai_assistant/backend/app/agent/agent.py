"""
AI Agent orchestrator — connects Ollama LLM with LangChain tools.

This is the core "brain" that:
  1. Takes a user message + conversation history
  2. Decides whether to use tools (function calling)
  3. Executes tools and feeds results back
  4. Returns a final natural language response

The agent uses a ReAct-style loop: Thought → Action → Observation → ... → Answer
"""

from __future__ import annotations

import json
import logging
from typing import AsyncIterator

from app.agent.llm_client import OllamaClient
from app.agent.prompts.system_prompt import SYSTEM_PROMPT
from app.agent.tools.run_pipeline import run_pipeline
from app.agent.tools.query_results import query_results
from app.agent.tools.list_modules import list_modules
from app.agent.tools.describe_data import describe_data
from app.agent.tools.get_file_content import get_file_content
from app.agent.tools.check_job_status import check_job_status

logger = logging.getLogger(__name__)

# ── Tool registry ──────────────────────────────────────────────────────────
# LangChain @tool-decorated functions with name and description attributes

TOOLS = [
    run_pipeline,
    query_results,
    list_modules,
    describe_data,
    get_file_content,
    check_job_status,
]

TOOL_BY_NAME = {t.name: t for t in TOOLS}

# ── Tool schemas for Ollama's native function calling ───────────────────────
TOOL_SCHEMAS = [
    {
        "type": "function",
        "function": {
            "name": "run_pipeline",
            "description": "Execute the multi-omics pipeline with specified modules and parameters. Use for RUNNING analyses.",
            "parameters": {
                "type": "object",
                "properties": {
                    "modules": {
                        "type": "array",
                        "items": {
                            "type": "string",
                            "enum": [
                                "transcriptome",
                                "metabolome",
                                "integration",
                                "comparative-trans",
                                "comparative-metab",
                                "comparative-integ",
                                "spatial-trans",
                                "epitrans",
                                "proteome",
                                "integration-3d",
                                "comparative-association",
                            ],
                        },
                        "description": "List of analysis modules to run",
                    },
                    "parameters": {
                        "type": "object",
                        "description": "Pipeline parameters. Key-value pairs matching run_workflow.sh options.",
                        "additionalProperties": True,
                    },
                },
                "required": ["modules", "parameters"],
            },
        },
    },
    {
        "type": "function",
        "function": {
            "name": "query_results",
            "description": "List result files and summary statistics of completed jobs. Does NOT return data values — use get_file_content to read specific contents.",
            "parameters": {
                "type": "object",
                "properties": {
                    "query": {
                        "type": "string",
                        "description": "Natural language hint, e.g. 'which files does the transcriptome run have?' (does not filter file contents)",
                    },
                    "job_id": {
                        "type": "string",
                        "description": "Optional: specific job ID to list files for",
                    },
                    "module": {
                        "type": "string",
                        "description": "Optional: filter by module (transcriptome, metabolome, integration)",
                    },
                },
                "required": ["query"],
            },
        },
    },
    {
        "type": "function",
        "function": {
            "name": "list_modules",
            "description": "List all available analysis modules and their descriptions.",
            "parameters": {"type": "object", "properties": {}},
        },
    },
    {
        "type": "function",
        "function": {
            "name": "describe_data",
            "description": "Inspect an input file/directory to verify its structure before analysis.",
            "parameters": {
                "type": "object",
                "properties": {
                    "file_path": {
                        "type": "string",
                        "description": "Absolute path to the file or directory",
                    },
                    "file_type": {
                        "type": "string",
                        "description": "Optional: csv, fastq, mzml, txt, fasta",
                    },
                },
                "required": ["file_path"],
            },
        },
    },
    {
        "type": "function",
        "function": {
            "name": "get_file_content",
            "description": "Read the content of a result file from a completed job.",
            "parameters": {
                "type": "object",
                "properties": {
                    "job_id": {
                        "type": "string",
                        "description": "Job UUID",
                    },
                    "file_path": {
                        "type": "string",
                        "description": "Relative path to the file within job output",
                    },
                    "n_lines": {
                        "type": "integer",
                        "description": "Max lines to read (default 50)",
                    },
                },
                "required": ["job_id", "file_path"],
            },
        },
    },
    {
        "type": "function",
        "function": {
            "name": "check_job_status",
            "description": "Check the current status and progress of a running/completed job.",
            "parameters": {
                "type": "object",
                "properties": {
                    "job_id": {
                        "type": "string",
                        "description": "Job UUID to check",
                    },
                },
                "required": ["job_id"],
            },
        },
    },
]


class OmicsAgent:
    """AI agent that orchestrates natural language → tool calls → pipeline actions."""

    def __init__(self, model: str | None = None):
        self.llm = OllamaClient()
        self.model = model

    def _build_messages(
        self,
        user_message: str,
        history: list[dict] | None = None,
    ) -> list[dict]:
        """Build the message list for the LLM call."""
        messages = [{"role": "system", "content": SYSTEM_PROMPT}]

        if history:
            # Include recent history (last 20 messages)
            for msg in history[-20:]:
                messages.append({
                    "role": msg.get("role", "user"),
                    "content": msg.get("content", ""),
                })

        messages.append({"role": "user", "content": user_message})
        return messages

    async def chat(
        self,
        user_message: str,
        history: list[dict] | None = None,
    ) -> str:
        """Single-turn chat: send a message, optionally call tools, return final answer."""
        messages = self._build_messages(user_message, history)

        max_turns = 5  # prevent infinite loops
        for _ in range(max_turns):
            response = await self.llm.chat(messages, model=self.model, temperature=0.1, tools=TOOL_SCHEMAS)

            msg = response.get("message", {})
            content = msg.get("content", "")

            # Check for tool calls (Ollama native format or text-based)
            tool_calls = msg.get("tool_calls", [])

            if not tool_calls:
                # Check if the LLM used a text-based tool call pattern
                tool_name, tool_args = self._parse_text_tool_call(content)
                if tool_name:
                    tool_calls = [{"function": {"name": tool_name, "arguments": tool_args}}]

            if tool_calls:
                # Execute tools
                for tc in tool_calls:
                    func_info = tc.get("function", {})
                    name = func_info.get("name", "")
                    args = func_info.get("arguments", {})

                    if isinstance(args, str):
                        try:
                            args = json.loads(args)
                        except json.JSONDecodeError:
                            args = {}

                    # Small local models often flatten nested tool arguments
                    # (e.g. put gene_matrix/output/threads at the top level
                    # instead of inside "parameters"). Re-nest before validation.
                    if name == "run_pipeline" and isinstance(args, dict) and "parameters" not in args:
                        flat_params = {k: v for k, v in args.items() if k != "modules"}
                        if flat_params:
                            args = {
                                "modules": args.get("modules", []),
                                "parameters": flat_params,
                            }

                    tool = TOOL_BY_NAME.get(name)
                    if tool:
                        try:
                            result = tool.invoke(args)
                            messages.append({"role": "assistant", "content": f"Calling tool: {name}..."})
                            messages.append({"role": "tool", "content": str(result), "name": name})
                        except Exception as e:
                            logger.exception(f"Tool {name} failed")
                            messages.append({
                                "role": "tool",
                                "content": f"Error: {e}",
                                "name": name,
                            })
                    else:
                        messages.append({
                            "role": "tool",
                            "content": f"Unknown tool: {name}. Available: {list(TOOL_BY_NAME.keys())}",
                            "name": name,
                        })
            else:
                # No tool calls — final answer
                return content

        # If we've used too many tool turns, return the last intermediate output
        # with an explicit disclaimer: this is NOT a final conclusion.
        last = messages[-1].get("content", "")
        note = (
            "（工具调用轮次已用尽，以下为中间输出，未形成最终结论）\n"
            "(Tool-call turns exhausted — intermediate output only; no final "
            "conclusion was reached.)"
        )
        return f"{note}\n\n{last}" if last else note

    async def chat_stream(
        self,
        user_message: str,
        history: list[dict] | None = None,
    ) -> AsyncIterator[str]:
        """Streaming chat: yields text chunks as they arrive.

        Tool calls are executed inline and results are injected into the stream.
        Handles both native Ollama tool_calls and text-based tool call patterns.
        """
        messages = self._build_messages(user_message, history)

        max_turns = 5
        for turn in range(max_turns):
            tool_calls_made = False
            full_content = ""
            # Collect native tool_calls that may arrive in chunks
            native_tool_calls: list[dict] = []

            async for chunk in self.llm.chat_stream(messages, model=self.model, temperature=0.1, tools=TOOL_SCHEMAS):
                msg = chunk.get("message", {})
                content_delta = msg.get("content", "")
                if content_delta:
                    full_content += content_delta
                    yield content_delta

                # Collect native Ollama tool_calls from chunks
                chunk_tool_calls = msg.get("tool_calls", [])
                if chunk_tool_calls:
                    native_tool_calls.extend(chunk_tool_calls)

            # After streaming response, detect tool calls
            # Priority 1: Native Ollama tool_calls from the final chunk
            # Priority 2: Text-based tool call patterns in the response
            tool_calls_to_execute: list[tuple[str, dict]] = []

            if native_tool_calls:
                for tc in native_tool_calls:
                    func_info = tc.get("function", {})
                    name = func_info.get("name", "")
                    args = func_info.get("arguments", {})
                    if isinstance(args, str):
                        try:
                            args = json.loads(args)
                        except json.JSONDecodeError:
                            args = {}
                    if name == "run_pipeline" and isinstance(args, dict) and "parameters" not in args:
                        flat_params = {k: v for k, v in args.items() if k != "modules"}
                        if flat_params:
                            args = {"modules": args.get("modules", []), "parameters": flat_params}
                    if name:
                        tool_calls_to_execute.append((name, args))
            else:
                # Fall back to text-based parsing
                tool_name, tool_args = self._parse_text_tool_call(full_content)
                if tool_name:
                    tool_calls_to_execute.append((tool_name, tool_args))

            for tool_name, tool_args in tool_calls_to_execute:
                tool_calls_made = True
                tool = TOOL_BY_NAME.get(tool_name)
                if tool:
                    try:
                        yield f"\n\n🔧 *调用工具: {tool_name}...*\n\n"
                        result = tool.invoke(tool_args)
                        yield f"\n{result}\n\n"
                        messages.append({"role": "assistant", "content": full_content})
                        messages.append({"role": "tool", "content": str(result), "name": tool_name})
                    except Exception as e:
                        yield f"\n❌ 工具执行失败: {e}\n"
                        messages.append({"role": "assistant", "content": full_content})
                        messages.append({"role": "tool", "content": f"Error: {e}", "name": tool_name})
                else:
                    yield f"\n❌ 未知工具: {tool_name}\n"

            if not tool_calls_made:
                break  # final answer delivered

        else:
            # Tool-turn budget exhausted (loop finished without break): the last
            # streamed content was intermediate tool output, not a conclusion.
            yield (
                "\n\n⚠️ （工具调用轮次已用尽，以上为中间输出，未形成最终结论）\n"
                "(Tool-call turns exhausted — intermediate output only; no final "
                "conclusion was reached.)\n"
            )

    def _parse_text_tool_call(self, content: str) -> tuple[str | None, dict]:
        """Parse text-based tool calls from LLM output.

        Supports formats like:
        - ```json\n{"name": "tool_name", "arguments": {...}}\n```
        - FUNCTION: tool_name\nARGS: {...}
        """
        import re

        # Try JSON block
        json_match = re.search(r'```json\s*(.*?)\s*```', content, re.DOTALL)
        if json_match:
            try:
                data = json.loads(json_match.group(1))
                if isinstance(data, dict) and "name" in data:
                    return data["name"], data.get("arguments", {})
            except json.JSONDecodeError:
                pass

        # Try FUNCTION/ARGS pattern
        func_match = re.search(
            r'(?:FUNCTION|TOOL)\s*:\s*(\w+)\s*\n\s*(?:ARGS|ARGUMENTS)\s*:\s*(\{.*?\})',
            content,
            re.DOTALL | re.IGNORECASE,
        )
        if func_match:
            try:
                return func_match.group(1), json.loads(func_match.group(2))
            except json.JSONDecodeError:
                pass

        return None, {}
