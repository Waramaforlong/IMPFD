import { useState, useEffect } from 'react'
import {
  Box, Typography, Paper, TextField, Button, List, ListItem,
  ListItemText, Divider, Alert, CircularProgress,
  Select, MenuItem, FormControl, InputLabel, alpha, Chip,
  Fade, Zoom,
} from '@mui/material'
import CheckCircleIcon from '@mui/icons-material/CheckCircle'
import ErrorOutlineIcon from '@mui/icons-material/ErrorOutline'
import AutoAwesomeIcon from '@mui/icons-material/AutoAwesome'
import MemoryIcon from '@mui/icons-material/Memory'
import StorageIcon from '@mui/icons-material/Storage'
import SettingsIcon from '@mui/icons-material/Settings'
import TuneIcon from '@mui/icons-material/Tune'
import api from '../api/client'
import { EMERALD, INDIGO, SLATE } from '../theme'

export default function SettingsPage() {
  const [models, setModels] = useState<string[]>([])
  const [selectedModel, setSelectedModel] = useState('qwen2.5:14b')
  const [ollamaStatus, setOllamaStatus] = useState<'ok' | 'error' | 'loading'>('loading')
  const [systemStatus, setSystemStatus] = useState<any>(null)
  const [threads, setThreads] = useState('8')

  const checkStatus = async () => {
    setOllamaStatus('loading')
    try {
      const resp = await api.get('/system/status')
      setSystemStatus(resp.data)
      setOllamaStatus(resp.data.ollama.available ? 'ok' : 'error')
      const modelsResp = await api.get('/system/models')
      setModels(modelsResp.data.models || [])
    } catch {
      setOllamaStatus('error')
    }
  }

  useEffect(() => { checkStatus() }, [])

  const SectionPaper = ({ icon, title, children, delay = 0 }: {
    icon: React.ReactNode; title: string; children: React.ReactNode; delay?: number
  }) => (
    <Zoom in timeout={400 + delay}>
      <Paper
        sx={{          p: 0,
          mb: 3,
          overflow: 'hidden',
          borderRadius: 3,
          border: `1px solid ${alpha(SLATE[200], 0.5)}`,
        }}
      >
        <Box
          sx={{
            px: 3,
            py: 2,
            borderBottom: `1px solid ${alpha(SLATE[100], 0.8)}`,
            bgcolor: alpha(SLATE[50], 0.6),
            display: 'flex',
            alignItems: 'center',
            gap: 1.5,
          }}
        >
          <Box sx={{ color: EMERALD[600] }}>{icon}</Box>
          <Typography variant="subtitle1" sx={{ fontWeight: 600 }}>
            {title}
          </Typography>
        </Box>
        <Box sx={{ p: 3 }}>{children}</Box>
      </Paper>
    </Zoom>
  )

  return (
    <Box sx={{ maxWidth: 720, mx: 'auto' }}>
      {/* Header */}
      <Box sx={{ mb: 4 }}>
        <Typography
          variant="h5"
          sx={{
            fontWeight: 800,
            background: `linear-gradient(135deg, ${SLATE[800]}, ${SLATE[600]})`,
            backgroundClip: 'text',
            WebkitBackgroundClip: 'text',
            WebkitTextFillColor: 'transparent',
          }}
        >
          系统设置
        </Typography>
        <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>          管理 Ollama 模型与工作流配置
        </Typography>
      </Box>

      {/* System status */}
      <SectionPaper icon={<MemoryIcon />} title="系统状态">
        <List dense disablePadding>
          <ListItem sx={{ px: 0 }}>
            <ListItemText
              primary={
                <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
                  Ollama 推理服务
                  {ollamaStatus === 'ok' ? (
                    <Chip icon={<CheckCircleIcon />} label="运行中" size="small" color="success" variant="outlined" />
                  ) : ollamaStatus === 'loading' ? (
                    <Chip icon={<CircularProgress size={12} />} label="检测中" size="small" variant="outlined" />
                  ) : (
                    <Chip icon={<ErrorOutlineIcon />} label="无法连接" size="small" color="error" variant="outlined" />
                  )}
                </Box>
              }
              secondary={ollamaStatus === 'ok' ? `已加载 ${models.length} 个模型` : '请检查 Ollama 服务是否启动'}
              primaryTypographyProps={{ fontWeight: 500 }}
            />
          </ListItem>
          <Divider sx={{ my: 0.5 }} />
          <ListItem sx={{ px: 0 }}>
            <ListItemText
              primary="可用模型"
              secondary={models.length > 0 ? models.join(', ') : '无可用模型'}
              primaryTypographyProps={{ fontWeight: 500 }}
            />
          </ListItem>
          <Divider sx={{ my: 0.5 }} />
          <ListItem sx={{ px: 0 }}>
            <ListItemText
              primary="工作流版本"
              secondary={systemStatus?.version || 'v3.1'}
              primaryTypographyProps={{ fontWeight: 500 }}
            />
          </ListItem>
        </List>
        <Button
          variant="outlined"
          size="small"          onClick={checkStatus}
          sx={{ mt: 2 }}
        >
          刷新状态
        </Button>
      </SectionPaper>

      {/* Model selection */}
      <SectionPaper icon={<AutoAwesomeIcon />} title="模型设置" delay={100}>
        <FormControl fullWidth sx={{ mb: 2.5 }}>
          <InputLabel>当前模型</InputLabel>
          <Select
            value={selectedModel}
            label="当前模型"
            onChange={(e) => setSelectedModel(e.target.value)}
            sx={{ borderRadius: 2 }}
          >
            {models.map((m) => (
              <MenuItem key={m} value={m}>{m}</MenuItem>
            ))}
          </Select>
        </FormControl>
        <Alert
          severity="info"
          sx={{
            borderRadius: 2,
            bgcolor: alpha(INDIGO[50], 0.6),
            color: INDIGO[800],
            '& .MuiAlert-icon': { color: INDIGO[500] },
          }}
        >
          推荐 <strong>qwen2.5:14b</strong> — 中英文双语支持最好。
          GPU 显存不足时可使用 <strong>qwen2.5:7b</strong> 或 <strong>llama3.1:8b</strong>。
        </Alert>
      </SectionPaper>

      {/* Workflow config */}
      <SectionPaper icon={<TuneIcon />} title="工作流配置" delay={200}>
        <TextField
          fullWidth
          label="工作流根目录"
          defaultValue="/app/workflow"
          disabled
          sx={{ mb: 2.5 }}
          helperText="在 docker-compose.yml 中配置"        />
        <TextField
          fullWidth
          label="工作空间目录"
          defaultValue="/app/workspace"
          disabled
          sx={{ mb: 2.5 }}
          helperText="输入数据和结果存储位置"
        />
        <TextField
          fullWidth
          label="默认线程数"
          value={threads}
          onChange={(e) => setThreads(e.target.value)}
          type="number"
          inputProps={{ min: 1, max: 64 }}
          sx={{ mb: 2.5 }}
          helperText="建议设为 CPU 核心数"
        />
        <Button
          variant="contained"
          size="medium"
          sx={{
            background: `linear-gradient(135deg, ${EMERALD[500]}, ${EMERALD[700]})`,
          }}
        >
          保存设置
        </Button>
      </SectionPaper>
    </Box>
  )
}
