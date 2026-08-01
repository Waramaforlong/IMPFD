"""Pydantic schemas for Chat."""

from datetime import datetime

from pydantic import BaseModel


class ChatMessageRequest(BaseModel):
    """A message from the user to the AI assistant."""

    conversation_id: str | None = None
    message: str


class ChatMessageResponse(BaseModel):
    """A single chat message."""

    id: str
    conversation_id: str
    role: str
    content: str
    tool_calls: dict | None = None
    created_at: datetime | None

    model_config = {"from_attributes": True}


class ConversationCreate(BaseModel):
    """Create a new conversation."""

    title: str = "New conversation"


class ConversationResponse(BaseModel):
    """Conversation metadata."""

    id: str
    title: str
    created_at: datetime | None
    updated_at: datetime | None

    model_config = {"from_attributes": True}
