"""REST endpoints for AI chat interaction."""

from __future__ import annotations

import json
import uuid

from fastapi import APIRouter, Depends, HTTPException, Query
from fastapi.responses import StreamingResponse
from sqlalchemy import select
from sqlalchemy.ext.asyncio import AsyncSession

from app.agent.agent import OmicsAgent
from app.database import get_db
from app.models.conversation import Conversation, Message
from app.schemas.chat import (
    ChatMessageRequest,
    ChatMessageResponse,
    ConversationCreate,
    ConversationResponse,
)

router = APIRouter(prefix="/api/v1/chat", tags=["chat"])

# Singleton agent
_agent: OmicsAgent | None = None


def get_agent() -> OmicsAgent:
    global _agent
    if _agent is None:
        _agent = OmicsAgent()
    return _agent


# ── Conversations ──────────────────────────────────────────────────────────

@router.post("/session", response_model=ConversationResponse, status_code=201)
async def create_conversation(
    body: ConversationCreate,
    db: AsyncSession = Depends(get_db),
):
    """Create a new chat conversation."""
    conv = Conversation(id=str(uuid.uuid4()), title=body.title)
    db.add(conv)
    await db.commit()
    await db.refresh(conv)
    return conv


@router.get("/sessions", response_model=list[ConversationResponse])
async def list_conversations(
    limit: int = Query(20, ge=1, le=100),
    db: AsyncSession = Depends(get_db),
):
    """List recent conversations."""
    stmt = select(Conversation).order_by(Conversation.updated_at.desc()).limit(limit)
    result = await db.execute(stmt)
    return list(result.scalars().all())


@router.get("/sessions/{conversation_id}", response_model=list[ChatMessageResponse])
async def get_conversation_history(
    conversation_id: str,
    db: AsyncSession = Depends(get_db),
):
    """Get all messages in a conversation."""
    stmt = (
        select(Message)
        .where(Message.conversation_id == conversation_id)
        .order_by(Message.created_at.asc())
    )
    result = await db.execute(stmt)
    return list(result.scalars().all())


@router.delete("/sessions/{conversation_id}")
async def delete_conversation(
    conversation_id: str,
    db: AsyncSession = Depends(get_db),
):
    """Delete a conversation and all its messages."""
    stmt = select(Conversation).where(Conversation.id == conversation_id)
    result = await db.execute(stmt)
    conv = result.scalar_one_or_none()
    if not conv:
        raise HTTPException(status_code=404, detail="Conversation not found")

    await db.delete(conv)
    await db.commit()
    return {"status": "deleted", "conversation_id": conversation_id}


# ── Messages ───────────────────────────────────────────────────────────────

@router.post("/message")
async def send_message(
    body: ChatMessageRequest,
    db: AsyncSession = Depends(get_db),
):
    """Send a message to the AI assistant.

    Returns a non-streaming response with the full answer.
    """
    agent = get_agent()

    # Create or get conversation
    if body.conversation_id:
        stmt = select(Conversation).where(Conversation.id == body.conversation_id)
        result = await db.execute(stmt)
        conv = result.scalar_one_or_none()
        if not conv:
            raise HTTPException(status_code=404, detail="Conversation not found")
    else:
        conv = Conversation(
            id=str(uuid.uuid4()),
            title=body.message[:80] or "New conversation",
        )
        db.add(conv)
        await db.commit()
        await db.refresh(conv)

    # Save user message
    user_msg = Message(
        id=str(uuid.uuid4()),
        conversation_id=conv.id,
        role="user",
        content=body.message,
    )
    db.add(user_msg)
    await db.commit()

    # Get conversation history (exclude the user message just saved to avoid duplication;
    # the agent will append the current message separately)
    history_stmt = (
        select(Message)
        .where(Message.conversation_id == conv.id)
        .order_by(Message.created_at.asc())
    )
    history_result = await db.execute(history_stmt)
    all_msgs = list(history_result.scalars().all())
    # Exclude the message we just inserted (last in chronological order)
    history = [
        {"role": m.role, "content": m.content}
        for m in (all_msgs[:-1] if all_msgs else [])
    ]

    # Get AI response
    answer = await agent.chat(body.message, history)

    # Save assistant message
    assistant_msg = Message(
        id=str(uuid.uuid4()),
        conversation_id=conv.id,
        role="assistant",
        content=answer,
    )
    db.add(assistant_msg)
    await db.commit()

    return {
        "conversation_id": conv.id,
        "message": answer,
    }


@router.post("/message/stream")
async def send_message_stream(
    body: ChatMessageRequest,
    db: AsyncSession = Depends(get_db),
):
    """Send a message and stream the response via Server-Sent Events (SSE)."""
    agent = get_agent()

    # Create or get conversation
    if body.conversation_id:
        stmt = select(Conversation).where(Conversation.id == body.conversation_id)
        result = await db.execute(stmt)
        conv = result.scalar_one_or_none()
        if not conv:
            raise HTTPException(status_code=404, detail="Conversation not found")
    else:
        conv = Conversation(
            id=str(uuid.uuid4()),
            title=body.message[:80] or "New conversation",
        )
        db.add(conv)
        await db.commit()
        await db.refresh(conv)

    # Save user message
    user_msg = Message(
        id=str(uuid.uuid4()),
        conversation_id=conv.id,
        role="user",
        content=body.message,
    )
    db.add(user_msg)
    await db.commit()

    # Get history (exclude the user message just saved to avoid duplication)
    history_stmt = (
        select(Message)
        .where(Message.conversation_id == conv.id)
        .order_by(Message.created_at.asc())
    )
    history_result = await db.execute(history_stmt)
    all_msgs = list(history_result.scalars().all())
    history = [
        {"role": m.role, "content": m.content}
        for m in (all_msgs[:-1] if all_msgs else [])
    ]

    async def event_generator():
        full_answer = ""
        try:
            async for chunk in agent.chat_stream(body.message, history):
                full_answer += chunk
                yield f"data: {json.dumps({'chunk': chunk}, ensure_ascii=False)}\n\n"
        except Exception as e:
            yield f"data: {json.dumps({'error': str(e)})}\n\n"

        # Save the full response
        async with async_session_factory() as session2:
            assistant_msg = Message(
                id=str(uuid.uuid4()),
                conversation_id=conv.id,
                role="assistant",
                content=full_answer,
            )
            session2.add(assistant_msg)
            await session2.commit()

        yield f"data: {json.dumps({'conversation_id': conv.id, 'done': True})}\n\n"

    from app.database import async_session_factory

    return StreamingResponse(
        event_generator(),
        media_type="text/event-stream",
        headers={
            "Cache-Control": "no-cache",
            "Connection": "keep-alive",
            "X-Accel-Buffering": "no",
        },
    )
