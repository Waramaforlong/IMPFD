import { useState, useEffect } from 'react'
import { useNavigate } from 'react-router-dom'
import {
  Box, Typography, Card, CardContent, Grid, Chip, Button,
  LinearProgress, IconButton, Collapse, alpha,
  Zoom, Fade,
} from '@mui/material'
import RefreshIcon from '@mui/icons-material/Refresh'
import ExpandMoreIcon from '@mui/icons-material/ExpandMore'
import PlayArrowIcon from '@mui/icons-material/PlayArrow'
import CheckCircleIcon from '@mui/icons-material/CheckCircle'
import ErrorIcon from '@mui/icons-material/Error'
import HourglassEmptyIcon from '@mui/icons-material/HourglassEmpty'
import CancelIcon from '@mui/icons-material/Cancel'
import BiotechIcon from '@mui/icons-material/Biotech'
import FolderOpenIcon from '@mui/icons-material/FolderOpen'
import api from '../api/client'
import { EMERALD, INDIGO, SLATE } from '../theme'

interface Job {
  id: string
  status: string
  module: string | null
  parameters: Record<string, any> | null
  output_dir: string | null
  exit_code: number | null
  error_message: string | null
  user_message: string | null
  created_at: string | null
  started_at: string | null
  completed_at: string | null
}

const STATUS_CONFIG: Record<string, {
  label: string; color: 'default' | 'primary' | 'success' | 'error' | 'warning';
  icon: React.ReactNode; gradient: string;
}> = {
  pending: {
    label: '等待中',
    color: 'default',
    icon: <HourglassEmptyIcon sx={{ fontSize: 14 }} />,
    gradient: `linear-gradient(135deg, ${alpha(SLATE[400], 0.1)}, ${alpha(SLATE[500], 0.15)})`,
  },
  running: {
    label: '运行中',
    color: 'primary',
    icon: <PlayArrowIcon sx={{ fontSize: 14 }} />,    gradient: `linear-gradient(135deg, ${alpha(INDIGO[400], 0.12)}, ${alpha(INDIGO[500], 0.18)})`,
  },
  completed: {
    label: '已完成',
    color: 'success',
    icon: <CheckCircleIcon sx={{ fontSize: 14 }} />,
    gradient: `linear-gradient(135deg, ${alpha(EMERALD[400], 0.12)}, ${alpha(EMERALD[500], 0.18)})`,
  },
  failed: {
    label: '失败',
    color: 'error',
    icon: <ErrorIcon sx={{ fontSize: 14 }} />,
    gradient: `linear-gradient(135deg, ${alpha('#EF4444', 0.1)}, ${alpha('#DC2626', 0.15)})`,
  },
  cancelled: {
    label: '已取消',
    color: 'warning',
    icon: <CancelIcon sx={{ fontSize: 14 }} />,
    gradient: `linear-gradient(135deg, ${alpha('#F59E0B', 0.1)}, ${alpha('#D97706', 0.15)})`,
  },
}

const STAT_CARDS = [
  { key: 'running', label: '运行中 / 等待中', icon: <PlayArrowIcon />, gradient: `linear-gradient(135deg, ${INDIGO[500]}, ${INDIGO[700]})`, getValue: (j: Job[]) => j.filter(j => j.status === 'running' || j.status === 'pending').length },
  { key: 'completed', label: '已完成', icon: <CheckCircleIcon />, gradient: `linear-gradient(135deg, ${EMERALD[500]}, ${EMERALD[700]})`, getValue: (j: Job[]) => j.filter(j => j.status === 'completed').length },
  { key: 'failed', label: '失败', icon: <ErrorIcon />, gradient: `linear-gradient(135deg, #EF4444, #DC2626)`, getValue: (j: Job[]) => j.filter(j => j.status === 'failed').length },
  { key: 'total', label: '总计', icon: <BiotechIcon />, gradient: `linear-gradient(135deg, ${SLATE[500]}, ${SLATE[700]})`, getValue: (j: Job[]) => j.length },
]

export default function DashboardPage() {
  const navigate = useNavigate()
  const [jobs, setJobs] = useState<Job[]>([])
  const [expandedJob, setExpandedJob] = useState<string | null>(null)
  const [loading, setLoading] = useState(false)

  const fetchJobs = async () => {
    setLoading(true)
    try {
      const resp = await api.get('/jobs', { params: { limit: 50 } })
      setJobs(resp.data)
    } catch (err) {
      console.error('Failed to fetch jobs', err)
    } finally {
      setLoading(false)
    }
  }
  useEffect(() => { fetchJobs() }, [])

  useEffect(() => {
    const hasRunning = jobs.some((j) => j.status === 'running' || j.status === 'pending')
    if (!hasRunning) return
    const timer = setInterval(fetchJobs, 5000)
    return () => clearInterval(timer)
  }, [jobs])

  return (
    <Box>
      {/* Header */}
      <Box sx={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', mb: 4 }}>
        <Box>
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
            任务仪表板
          </Typography>
          <Typography variant="body2" color="text.secondary" sx={{ mt: 0.5 }}>
            实时监控分析任务状态
          </Typography>
        </Box>
        <IconButton
          onClick={fetchJobs}
          disabled={loading}
          sx={{
            bgcolor: alpha(EMERALD[50], 0.8),
            color: EMERALD[600],
            '&:hover': { bgcolor: alpha(EMERALD[100], 0.9) },
            transition: 'all 0.3s',
          }}
        >
          <RefreshIcon sx={{ animation: loading ? 'spin 1s linear infinite' : 'none', '@keyframes spin': { '100%': { transform: 'rotate(360deg)' } } }} />
        </IconButton>
      </Box>
      {/* Stat cards */}
      <Grid container spacing={2.5} sx={{ mb: 4 }}>
        {STAT_CARDS.map((card, i) => (
          <Grid item xs={6} sm={3} key={card.key}>
            <Zoom in timeout={300 + i * 100}>
              <Card
                sx={{
                  background: card.gradient,
                  border: 'none',
                  color: '#fff',
                  overflow: 'visible',
                }}
              >
                <CardContent sx={{ py: 2.5, px: 3 }}>
                  <Box sx={{ display: 'flex', justifyContent: 'space-between', alignItems: 'flex-start' }}>
                    <Box>
                      <Typography
                        variant="h3"
                        sx={{ fontWeight: 800, mb: 0.5, lineHeight: 1 }}
                      >
                        {card.getValue(jobs)}
                      </Typography>
                      <Typography
                        variant="caption"
                        sx={{ opacity: 0.85, fontWeight: 500, fontSize: 12 }}
                      >
                        {card.label}
                      </Typography>
                    </Box>
                    <Box sx={{ opacity: 0.3, mt: 0.5 }}>
                      {card.icon}
                    </Box>
                  </Box>
                </CardContent>
              </Card>
            </Zoom>
          </Grid>
        ))}
      </Grid>

      {/* Job list */}
      {jobs.length === 0 ? (
        <Fade in timeout={600}>
          <Card sx={{ textAlign: 'center', py: 8 }}>
            <CardContent>              <BiotechIcon sx={{ fontSize: 56, color: alpha(EMERALD[300], 0.5), mb: 2 }} />
              <Typography variant="h6" color="text.secondary" gutterBottom>
                还没有分析任务
              </Typography>
              <Typography variant="body2" color="text.disabled">
                去 <a href="/" style={{ color: EMERALD[600], textDecoration: 'none', fontWeight: 600 }}>AI 对话</a> 页面告诉 AI 你想做什么分析吧！
              </Typography>
            </CardContent>
          </Card>
        </Fade>
      ) : (
        jobs.map((job, i) => {
          const cfg = STATUS_CONFIG[job.status] || STATUS_CONFIG.pending
          const isExpanded = expandedJob === job.id
          return (
            <Fade in timeout={400 + i * 60} key={job.id}>
              <Card
                sx={{
                  mb: 2,
                  cursor: 'pointer',
                  transition: 'all 0.25s ease',
                  '&:hover': { transform: 'translateY(-1px)' },
                  background: isExpanded ? cfg.gradient : undefined,
                }}
                onClick={() => setExpandedJob(isExpanded ? null : job.id)}
              >
                <CardContent sx={{ py: 2.5, px: 3 }}>
                  <Box sx={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center' }}>
                    <Box sx={{ display: 'flex', alignItems: 'center', gap: 2 }}>
                      <Chip
                        icon={cfg.icon}
                        label={cfg.label}
                        color={cfg.color}
                        size="small"
                        sx={{ fontWeight: 600, minWidth: 90 }}
                      />
                      <Box>
                        <Typography variant="subtitle2" sx={{ fontWeight: 600 }}>
                          {job.module || '多模块分析'}
                        </Typography>
                        <Typography variant="caption" color="text.secondary">
                          {job.user_message || '无描述'} ·{' '}
                          {job.created_at
                            ? new Date(job.created_at).toLocaleString('zh-CN', { month: 'short', day: 'numeric', hour: '2-digit', minute: '2-digit' })
                            : ''}                        </Typography>
                      </Box>
                    </Box>
                    <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
                      {job.status === 'completed' && (
                        <Button
                          size="small"
                          variant="outlined"
                          startIcon={<FolderOpenIcon sx={{ fontSize: 16 }} />}
                          onClick={(e) => { e.stopPropagation(); navigate(`/results/${job.id}`) }}
                          sx={{ borderRadius: 2, fontSize: 12 }}
                        >
                          查看结果
                        </Button>
                      )}
                      <Typography variant="caption" color="text.disabled" sx={{ fontFamily: 'monospace' }}>
                        {job.id.slice(0, 8)}...
                      </Typography>
                      <IconButton size="small" sx={{ transform: isExpanded ? 'rotate(180deg)' : 'none', transition: '0.3s' }}>
                        <ExpandMoreIcon />
                      </IconButton>
                    </Box>
                  </Box>
                  {job.status === 'running' && <LinearProgress sx={{ mt: 1.5 }} />}
                </CardContent>
                <Collapse in={isExpanded}>
                  <CardContent sx={{ pt: 0, pb: 3, px: 3 }}>
                    <Box
                      sx={{
                        bgcolor: alpha('#fff', 0.7),
                        borderRadius: 2,
                        p: 2,
                        fontFamily: 'monospace',
                        fontSize: 12,
                        whiteSpace: 'pre-wrap',
                        wordBreak: 'break-all',
                        color: SLATE[600],
                        maxHeight: 300,
                        overflow: 'auto',
                        border: `1px solid ${alpha(SLATE[200], 0.5)}`,
                      }}
                    >
                      {job.error_message || [
                        `任务 ID: ${job.id}`,
                        `状态: ${job.status}`,
                        `模块: ${job.module || 'N/A'}`,
                        `输出目录: ${job.output_dir || 'N/A'}`,
                        job.started_at ? `开始时间: ${new Date(job.started_at).toLocaleString('zh-CN')}` : null,
                        job.completed_at ? `完成时间: ${new Date(job.completed_at).toLocaleString('zh-CN')}` : null,
                      ].filter(Boolean).join('\n')}
                    </Box>
                  </CardContent>
                </Collapse>
              </Card>
            </Fade>
          )        })
      )}
    </Box>
  )
}
