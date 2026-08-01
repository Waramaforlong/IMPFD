import { create } from 'zustand'

export interface ChatMessage {
  id: string
  role: 'user' | 'assistant' | 'system'
  content: string
  created_at?: string
}

interface ChatStore {
  conversationId: string | null
  messages: ChatMessage[]
  isLoading: boolean
  setConversationId: (id: string | null) => void
  addMessage: (msg: ChatMessage) => void
  setLoading: (loading: boolean) => void
  clearMessages: () => void
}

export const useChatStore = create<ChatStore>((set) => ({
  conversationId: null,
  messages: [],
  isLoading: false,
  setConversationId: (id) => set({ conversationId: id }),
  addMessage: (msg) => set((s) => ({ messages: [...s.messages, msg] })),
  setLoading: (loading) => set({ isLoading: loading }),
  clearMessages: () => set({ messages: [], conversationId: null }),
}))
