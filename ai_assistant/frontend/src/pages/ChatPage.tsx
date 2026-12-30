import { useState, useRef, useEffect, useCallback } from 'react'
import {
  Box, TextField, IconButton, Paper, Typography, Avatar,
  CircularProgress, Chip, alpha, Fade, Zoom,
} from '@mui/material'
import SendIcon from '@mui/icons-material/Send'
import SmartToyIcon from '@mui/icons-material/SmartToy'
import PersonIcon from '@mui/icons-material/Person'
import BiotechIcon from '@mui/icons-material/Biotech'
import PsychologyIcon from '@mui/icons-material/Psychology'
import AutoAwesomeIcon from '@mui/icons-material/AutoAwesome'
import ReactMarkdown from 'react-markdown'
import { useChatStore } from '../store/chatStore'
import api from '../api/client'
import { EMERALD, INDIGO, SLATE } from '../theme'

const QUICK_HINTS = [
  { label: '🧬 运行转录组分析', icon: <BiotechIcon sx={{ fontSize: 14 }} /> },
  { label: '🔬 查看差异代谢物', icon: <PsychologyIcon sx={{ fontSize: 14 }} /> },
  { label: '🔗 做多组学整合', icon: <AutoAwesomeIcon sx={{ fontSize: 14 }} /> },
  { label: '📊 查看结果文件清单', icon: <BiotechIcon sx={{ fontSize: 14 }} /> },
]

export default function ChatPage() {
  const [input, setInput] = useState('')
  const [isFocused, setIsFocused] = useState(false)
  const messagesEndRef = useRef<HTMLDivElement>(null)
  const inputRef = useRef<HTMLInputElement>(null)
  const {
    conversationId, messages, isLoading,
    setConversationId, addMessage, setLoading,
  } = useChatStore()

  const scrollToBottom = useCallback(() => {
    messagesEndRef.current?.scrollIntoView({ behavior: 'smooth' })
  }, [])

  useEffect(() => { scrollToBottom() }, [messages, scrollToBottom])

  const sendMessage = async () => {
    const text = input.trim()
    if (!text || isLoading) return

    const userMsg = {
      id: Date.now().toString(),      role: 'user' as const,
      content: text,
    }
    addMessage(userMsg)
    setInput('')
    setLoading(true)

    try {
      const resp = await api.post('/chat/message', {
        conversation_id: conversationId,
        message: text,
      })
      const data = resp.data
      setConversationId(data.conversation_id)
      addMessage({
        id: (Date.now() + 1).toString(),
        role: 'assistant',
        content: data.message,
      })
    } catch (err: any) {
      addMessage({
        id: (Date.now() + 1).toString(),
        role: 'assistant',
        content: `❌ 出错了: ${err.message || '未知错误'}`,
      })
    } finally {
      setLoading(false)
    }
  }

  const handleKeyDown = (e: React.KeyboardEvent) => {
    if (e.key === 'Enter' && !e.shiftKey) {
      e.preventDefault()
      sendMessage()
    }
  }

  const hasMessages = messages.length > 0

  return (
    <Box sx={{ display: 'flex', flexDirection: 'column', height: 'calc(100vh - 80px)', maxWidth: 900, mx: 'auto' }}>
      {/* Header */}
      <Fade in timeout={600}>
        <Box sx={{ mb: hasMessages ? 2 : 0 }}>
          {hasMessages ? (            <Box sx={{ display: 'flex', alignItems: 'center', gap: 1.5 }}>
              <Box
                sx={{
                  width: 8, height: 8, borderRadius: '50%',
                  background: `linear-gradient(135deg, ${EMERALD[400]}, ${EMERALD[600]})`,
                  boxShadow: `0 0 8px ${alpha(EMERALD[500], 0.5)}`,
                }}
              />
              <Typography variant="subtitle2" sx={{ color: 'text.secondary', fontWeight: 500 }}>
                AI 分析助手 · 在线
              </Typography>
            </Box>
          ) : (
            <Box sx={{ textAlign: 'center', mt: { xs: 4, md: 10 }, mb: 4 }}>
              {/* Hero icon */}
              <Zoom in timeout={500}>
                <Box
                  sx={{
                    width: 80,
                    height: 80,
                    borderRadius: 4,
                    mx: 'auto',
                    mb: 3,
                    background: `linear-gradient(135deg, ${EMERALD[400]}, ${EMERALD[700]})`,
                    display: 'flex',
                    alignItems: 'center',
                    justifyContent: 'center',
                    boxShadow: `0 8px 32px ${alpha(EMERALD[600], 0.3)}`,
                  }}
                >
                  <BiotechIcon sx={{ fontSize: 40, color: '#fff' }} />
                </Box>
              </Zoom>

              <Fade in timeout={800}>
                <Box>
                  <Typography
                    variant="h4"
                    sx={{
                      fontWeight: 800,
                      background: `linear-gradient(135deg, ${EMERALD[700]}, ${INDIGO[600]})`,
                      backgroundClip: 'text',
                      WebkitBackgroundClip: 'text',
                      WebkitTextFillColor: 'transparent',
                      mb: 1,                    }}
                  >
                    统一组学 AI 助手
                  </Typography>
                  <Typography variant="body1" sx={{ color: 'text.secondary', maxWidth: 480, mx: 'auto', lineHeight: 1.8 }}>
                    我可以帮你运行转录组、代谢组、多组学整合分析。
                    <br />
                    试试告诉我你想做的分析吧。
                  </Typography>
                </Box>
              </Fade>

              {/* Quick hints */}
              <Fade in timeout={1200}>
                <Box sx={{ mt: 4, display: 'flex', gap: 1, flexWrap: 'wrap', justifyContent: 'center' }}>
                  {QUICK_HINTS.map((hint) => (
                    <Chip
                      key={hint.label}
                      icon={hint.icon}
                      label={hint.label}
                      variant="outlined"
                      clickable
                      onClick={() => {
                        setInput(hint.label)
                        inputRef.current?.focus()
                      }}
                      sx={{
                        py: 2.5,
                        px: 0.5,
                        fontSize: 13,
                        fontWeight: 500,
                        borderColor: alpha(SLATE[300], 0.7),
                        bgcolor: alpha('#fff', 0.7),
                        backdropFilter: 'blur(4px)',
                        transition: 'all 0.2s ease',
                        '&:hover': {
                          bgcolor: alpha(EMERALD[50], 0.9),
                          borderColor: EMERALD[300],
                          transform: 'translateY(-2px)',
                          boxShadow: `0 4px 12px ${alpha(EMERALD[200], 0.4)}`,
                        },
                      }}
                    />
                  ))}
                </Box>
              </Fade>
            </Box>
          )}
        </Box>
      </Fade>

      {/* Messages area */}
      {hasMessages && (
        <Paper
          variant="outlined"
          sx={{
            flex: 1,
            overflow: 'auto',
            p: 2.5,
            mb: 2,
            bgcolor: alpha('#fff', 0.6),
            backdropFilter: 'blur(8px)',
            borderRadius: 3,
            borderColor: alpha(SLATE[200], 0.6),
          }}
        >
          {messages.map((msg, i) => (
            <Fade in key={msg.id} timeout={400}>
              <Box
                sx={{
                  display: 'flex',
                  gap: 1.5,
                  mb: 2.5,
                  justifyContent: msg.role === 'user' ? 'flex-end' : 'flex-start',
                }}
              >
                {msg.role === 'assistant' && (
                  <Avatar
                    sx={{
                      width: 36, height: 36,
                      bgcolor: EMERALD[100],
                      color: EMERALD[700],
                      boxShadow: `0 2px 8px ${alpha(EMERALD[300], 0.3)}`,
                    }}
                  >
                    <SmartToyIcon sx={{ fontSize: 18 }} />
                  </Avatar>
                )}
                <Paper
                  sx={{                    p: 2,
                    maxWidth: '75%',
                    bgcolor: msg.role === 'user'
                      ? `linear-gradient(135deg, ${EMERALD[600]}, ${EMERALD[700]})`
                      : '#FFFFFF',
                    color: msg.role === 'user' ? '#fff' : 'text.primary',
                    borderRadius: msg.role === 'user' ? '18px 18px 6px 18px' : '18px 18px 18px 6px',
                    boxShadow: msg.role === 'user'
                      ? `0 4px 14px ${alpha(EMERALD[600], 0.3)}`
                      : `0 1px 3px ${alpha(SLATE[900], 0.06)}`,
                    border: msg.role === 'assistant'
                      ? `1px solid ${alpha(SLATE[200], 0.5)}`
                      : 'none',
                  }}
                >
                  {msg.role === 'assistant' ? (
                    <Box
                      sx={{
                        '& p': { my: 0.5, lineHeight: 1.7 },
                        '& pre': { overflow: 'auto', borderRadius: 2, fontSize: 13 },
                        '& code': {
                          fontSize: 13,
                          px: 0.6,
                          py: 0.2,
                          borderRadius: 1,
                          bgcolor: alpha(INDIGO[50], 0.8),
                          color: INDIGO[700],
                        },
                        '& h1, & h2, & h3': { mt: 2, mb: 1 },
                        '& ul, & ol': { pl: 2.5 },
                        '& a': { color: EMERALD[600] },
                        '& blockquote': {
                          borderLeft: `3px solid ${EMERALD[300]}`,
                          pl: 2,
                          ml: 0,
                          color: 'text.secondary',
                        },
                      }}
                    >
                      <ReactMarkdown>{msg.content}</ReactMarkdown>
                    </Box>
                  ) : (
                    <Typography variant="body1" sx={{ whiteSpace: 'pre-wrap', lineHeight: 1.6 }}>
                      {msg.content}
                    </Typography>                  )}
                </Paper>
                {msg.role === 'user' && (
                  <Avatar
                    sx={{
                      width: 36, height: 36,
                      bgcolor: INDIGO[100],
                      color: INDIGO[600],
                      boxShadow: `0 2px 8px ${alpha(INDIGO[300], 0.3)}`,
                    }}
                  >
                    <PersonIcon sx={{ fontSize: 18 }} />
                  </Avatar>
                )}
              </Box>
            </Fade>
          ))}

          {/* Typing indicator */}
          {isLoading && (
            <Fade in timeout={300}>
              <Box sx={{ display: 'flex', gap: 1.5, mb: 2 }}>
                <Avatar
                  sx={{
                    width: 36, height: 36,
                    bgcolor: EMERALD[100],
                    color: EMERALD[700],
                  }}
                >
                  <SmartToyIcon sx={{ fontSize: 18 }} />
                </Avatar>
                <Paper
                  sx={{
                    p: 2,
                    display: 'flex',
                    alignItems: 'center',
                    gap: 1,
                    borderRadius: '18px 18px 18px 6px',
                    border: `1px solid ${alpha(SLATE[200], 0.5)}`,
                  }}
                >
                  {[0, 1, 2].map((i) => (
                    <Box
                      key={i}
                      sx={{                        width: 7,
                        height: 7,
                        borderRadius: '50%',
                        bgcolor: EMERALD[400],
                        animation: 'pulse 1.4s ease-in-out infinite',
                        animationDelay: `${i * 0.2}s`,
                        '@keyframes pulse': {
                          '0%, 80%, 100%': { opacity: 0.3, transform: 'scale(0.8)' },
                          '40%': { opacity: 1, transform: 'scale(1.2)' },
                        },
                      }}
                    />
                  ))}
                </Paper>
              </Box>
            </Fade>
          )}

          <div ref={messagesEndRef} />
        </Paper>
      )}

      {/* Input bar */}
      <Paper
        elevation={isFocused ? 4 : 1}
        sx={{
          display: 'flex',
          gap: 1,
          p: 1,
          bgcolor: '#FFFFFF',
          borderRadius: 3,
          border: `1.5px solid ${isFocused ? EMERALD[400] : alpha(SLATE[200], 0.6)}`,
          transition: 'all 0.3s ease',
          boxShadow: isFocused
            ? `0 8px 30px ${alpha(EMERALD[200], 0.4)}`
            : `0 1px 3px ${alpha(SLATE[900], 0.04)}`,
        }}
      >
        <TextField
          fullWidth
          multiline
          maxRows={4}
          placeholder="输入分析指令，如: 帮我运行转录组分析..."
          value={input}
          onChange={(e) => setInput(e.target.value)}          onKeyDown={handleKeyDown}
          onFocus={() => setIsFocused(true)}
          onBlur={() => setIsFocused(false)}
          disabled={isLoading}
          inputRef={inputRef}
          variant="standard"
          InputProps={{ disableUnderline: true }}
          sx={{
            '& .MuiInputBase-root': {
              px: 1.5,
              py: 0.5,
              fontSize: 15,
            },
          }}
        />
        <IconButton
          onClick={sendMessage}
          disabled={!input.trim() || isLoading}
          sx={{
            alignSelf: 'flex-end',
            width: 44,
            height: 44,
            color: '#fff',
            bgcolor: input.trim() && !isLoading
              ? `linear-gradient(135deg, ${EMERALD[500]}, ${EMERALD[700]})`
              : alpha(SLATE[200], 0.8),
            borderRadius: 2.5,
            transition: 'all 0.3s ease',
            '&:hover': {
              bgcolor: input.trim() && !isLoading
                ? `linear-gradient(135deg, ${EMERALD[600]}, ${EMERALD[800]})`
                : undefined,
              boxShadow: input.trim() && !isLoading
                ? `0 4px 16px ${alpha(EMERALD[500], 0.4)}`
                : undefined,
            },
            '&.Mui-disabled': {
              bgcolor: alpha(SLATE[200], 0.5),
              color: SLATE[400],
            },
          }}
        >
          <SendIcon sx={{ fontSize: 20 }} />
        </IconButton>
      </Paper>    </Box>
  )
}
