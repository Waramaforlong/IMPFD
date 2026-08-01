import { describe, it, expect, beforeEach } from 'vitest'
import { useChatStore } from '../store/chatStore'

describe('chatStore', () => {
  beforeEach(() => {
    useChatStore.setState({
      conversationId: null,
      messages: [],
      isLoading: false,
    })
  })

  it('starts with empty state', () => {
    const state = useChatStore.getState()
    expect(state.conversationId).toBeNull()
    expect(state.messages).toHaveLength(0)
    expect(state.isLoading).toBe(false)
  })

  it('adds a message', () => {
    useChatStore.getState().addMessage({
      id: '1',
      role: 'user',
      content: 'Hello',
    })
    const state = useChatStore.getState()
    expect(state.messages).toHaveLength(1)
    expect(state.messages[0].content).toBe('Hello')
    expect(state.messages[0].role).toBe('user')
  })

  it('appends messages in order', () => {
    const store = useChatStore.getState()
    store.addMessage({ id: '1', role: 'user', content: 'Q1' })
    store.addMessage({ id: '2', role: 'assistant', content: 'A1' })
    store.addMessage({ id: '3', role: 'user', content: 'Q2' })

    expect(useChatStore.getState().messages).toHaveLength(3)
    expect(useChatStore.getState().messages[0].content).toBe('Q1')
    expect(useChatStore.getState().messages[2].content).toBe('Q2')
  })

  it('sets conversation ID', () => {
    useChatStore.getState().setConversationId('conv-123')
    expect(useChatStore.getState().conversationId).toBe('conv-123')  })

  it('toggles loading state', () => {
    useChatStore.getState().setLoading(true)
    expect(useChatStore.getState().isLoading).toBe(true)
    useChatStore.getState().setLoading(false)
    expect(useChatStore.getState().isLoading).toBe(false)
  })

  it('clears messages and conversation', () => {
    const store = useChatStore.getState()
    store.setConversationId('conv-abc')
    store.addMessage({ id: '1', role: 'user', content: 'test' })
    store.clearMessages()

    const state = useChatStore.getState()
    expect(state.messages).toHaveLength(0)
    expect(state.conversationId).toBeNull()
  })
})
