import { useState, useEffect } from 'react'
import { useParams } from 'react-router-dom'
import {
  Box, Typography, List, ListItemButton, ListItemIcon, ListItemText,
  Paper, Alert, CircularProgress, Button, TextField,
  alpha, Zoom, Chip, Divider,
} from '@mui/material'
import ImageIcon from '@mui/icons-material/Image'
import TableChartIcon from '@mui/icons-material/TableChart'
import HtmlIcon from '@mui/icons-material/Html'
import InsertDriveFileIcon from '@mui/icons-material/InsertDriveFile'
import DescriptionIcon from '@mui/icons-material/Description'
import FolderOpenIcon from '@mui/icons-material/FolderOpen'
import SearchIcon from '@mui/icons-material/Search'
import DownloadIcon from '@mui/icons-material/Download'
import BiotechIcon from '@mui/icons-material/Biotech'
import api from '../api/client'
import { EMERALD, INDIGO, SLATE } from '../theme'

interface JobSummary {
  job_id: string
  status: string
  module: string | null
  output_dir: string | null
  total_files: number
  by_category: Record<string, number>
}

interface FileTree {
  [category: string]: Array<{
    id: string
    file_path: string
    file_type: string
    file_size: number
    description: string | null
  }>
}

const FILE_ICONS: Record<string, React.ReactNode> = {
  png: <ImageIcon />, jpg: <ImageIcon />, svg: <ImageIcon />, pdf: <ImageIcon />,
  csv: <TableChartIcon />, tsv: <TableChartIcon />, xlsx: <TableChartIcon />,
  html: <HtmlIcon />,
  log: <DescriptionIcon />, txt: <DescriptionIcon />,
}
const FILE_COLORS: Record<string, string> = {
  png: EMERALD[500], jpg: EMERALD[500], svg: EMERALD[500], pdf: '#EF4444',
  csv: INDIGO[500], tsv: INDIGO[500], xlsx: INDIGO[500],
  html: '#F59E0B',
  log: SLATE[500], txt: SLATE[500],
}

export default function ResultsPage() {
  const { jobId: paramJobId } = useParams()
  const [jobId, setJobId] = useState(paramJobId || '')
  const [summary, setSummary] = useState<JobSummary | null>(null)
  const [files, setFiles] = useState<FileTree>({})
  const [selectedFile, setSelectedFile] = useState<string | null>(null)
  const [loading, setLoading] = useState(false)
  const [error, setError] = useState<string | null>(null)

  useEffect(() => {
    if (jobId) loadResults()
  }, [jobId])

  const loadResults = async () => {
    setLoading(true)
    setError(null)
    try {
      const [summaryResp, filesResp] = await Promise.all([
        api.get(`/results/${jobId}/summary`),
        api.get(`/results/${jobId}/files`),
      ])
      setSummary(summaryResp.data)
      setFiles(filesResp.data.categories)
    } catch (err: any) {
      setError(err.response?.data?.detail || 'Failed to load results')
    } finally {
      setLoading(false)
    }
  }

  const getFileUrl = (path: string) => `/api/v1/results/${jobId}/files/${path}`

  if (loading) {
    return (
      <Box sx={{ textAlign: 'center', mt: 16 }}>
        <CircularProgress size={48} sx={{ color: EMERALD[500], mb: 2 }} />
        <Typography color="text.secondary">加载结果中...</Typography>
      </Box>    )
  }

  if (error) {
    return (
      <Box sx={{ maxWidth: 600, mx: 'auto', mt: 8 }}>
        <Alert severity="error" sx={{ borderRadius: 3 }}>{error}</Alert>
      </Box>
    )
  }

  // ── Job ID input screen ──
  if (!jobId || !summary) {
    return (
      <Box sx={{ maxWidth: 560, mx: 'auto' }}>
        <Zoom in timeout={500}>
          <Box sx={{ textAlign: 'center', mb: 4, mt: 4 }}>
            <Box
              sx={{
                width: 72, height: 72, borderRadius: 4, mx: 'auto', mb: 3,
                background: `linear-gradient(135deg, ${INDIGO[400]}, ${INDIGO[600]})`,
                display: 'flex', alignItems: 'center', justifyContent: 'center',
                boxShadow: `0 8px 32px ${alpha(INDIGO[500], 0.3)}`,
              }}
            >
              <FolderOpenIcon sx={{ fontSize: 36, color: '#fff' }} />
            </Box>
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
              结果浏览
            </Typography>
            <Typography variant="body2" color="text.secondary" sx={{ mt: 1 }}>
              输入任务 ID 查看分析结果文件
            </Typography>
          </Box>
        </Zoom>
        <Paper
          sx={{
            p: 2,
            display: 'flex',
            gap: 1.5,
            borderRadius: 3,
            border: `1px solid ${alpha(SLATE[200], 0.5)}`,
          }}
        >
          <TextField
            fullWidth
            placeholder="粘贴任务 ID..."
            value={jobId}
            onChange={(e) => setJobId(e.target.value)}
            onKeyDown={(e) => e.key === 'Enter' && jobId && loadResults()}
            variant="standard"
            InputProps={{ disableUnderline: true, startAdornment: <SearchIcon sx={{ mr: 1, color: 'text.disabled' }} /> }}
            sx={{ '& .MuiInputBase-root': { px: 1, py: 0.5 } }}
          />
          <Button
            variant="contained"
            onClick={loadResults}
            disabled={!jobId}
            sx={{
              px: 3,
              background: `linear-gradient(135deg, ${INDIGO[500]}, ${INDIGO[700]})`,
              '&:hover': { background: `linear-gradient(135deg, ${INDIGO[600]}, ${INDIGO[800]})` },
            }}
          >
            查看
          </Button>
        </Paper>
      </Box>
    )
  }

  // ── Results screen ──
  const selectedFileInfo = Object.values(files).flat().find(f => f.file_path === selectedFile)
  const totalFiles = Object.values(files).flat().length

  return (
    <Box>
      {/* Summary header */}
      <Box sx={{ mb: 3, display: 'flex', alignItems: 'center', gap: 3, flexWrap: 'wrap' }}>
        <Box>          <Typography variant="h5" sx={{ fontWeight: 800 }}>结果浏览</Typography>
          <Box sx={{ display: 'flex', gap: 1, mt: 1 }}>
            <Chip
              label={`任务 ${jobId.slice(0, 8)}...`}
              size="small"
              icon={<BiotechIcon sx={{ fontSize: 14 }} />}
              variant="outlined"
            />
            <Chip
              label={`${totalFiles} 个文件`}
              size="small"
              color="primary"
              variant="outlined"
            />
            <Chip
              label={summary.status}
              size="small"
              color={summary.status === 'completed' ? 'success' : 'default'}
              variant="outlined"
            />
          </Box>
        </Box>
      </Box>

      <Box sx={{ display: 'flex', gap: 2.5, height: 'calc(100vh - 220px)' }}>
        {/* File tree sidebar */}
        <Paper
          variant="outlined"
          sx={{
            width: 300,
            flexShrink: 0,
            overflow: 'auto',
            borderRadius: 3,
            borderColor: alpha(SLATE[200], 0.6),
            bgcolor: alpha('#fff', 0.6),
            backdropFilter: 'blur(8px)',
          }}
        >
          <List dense disablePadding>
            {Object.entries(files).map(([category, fileList], catIdx) => (
              <Box key={category}>
                <Box
                  sx={{
                    px: 2.5,
                    py: 1.5,                    bgcolor: alpha(SLATE[50], 0.8),
                    display: 'flex',
                    alignItems: 'center',
                    justifyContent: 'space-between',
                  }}
                >
                  <Typography variant="caption" sx={{ fontWeight: 700, color: 'text.secondary', textTransform: 'uppercase', letterSpacing: '0.05em', fontSize: 11 }}>
                    {category}
                  </Typography>
                  <Chip label={fileList.length} size="small" sx={{ fontSize: 11, height: 20 }} />
                </Box>
                {catIdx > 0 && <Divider />}
                {fileList.map((f) => (
                  <ListItemButton
                    key={f.id}
                    selected={selectedFile === f.file_path}
                    onClick={() => setSelectedFile(f.file_path)}
                    sx={{ pl: 3, py: 0.8 }}
                  >
                    <ListItemIcon sx={{ minWidth: 32, color: FILE_COLORS[f.file_type] || SLATE[400] }}>
                      {FILE_ICONS[f.file_type] || <InsertDriveFileIcon />}
                    </ListItemIcon>
                    <ListItemText
                      primary={f.file_path.split('/').pop()}
                      secondary={f.description || `${(f.file_size / 1024).toFixed(1)} KB`}
                      primaryTypographyProps={{ fontSize: 13, noWrap: true, fontWeight: selectedFile === f.file_path ? 600 : 400 }}
                      secondaryTypographyProps={{ fontSize: 11, noWrap: true }}
                    />
                  </ListItemButton>
                ))}
              </Box>
            ))}
          </List>
        </Paper>

        {/* File viewer */}
        <Paper
          variant="outlined"
          sx={{
            flex: 1,
            overflow: 'auto',
            p: 2.5,
            borderRadius: 3,
            borderColor: alpha(SLATE[200], 0.6),
            bgcolor: alpha('#fff', 0.6),            backdropFilter: 'blur(8px)',
          }}
        >
          {selectedFile && selectedFileInfo ? (
            <>
              {/* File header */}
              <Box sx={{ display: 'flex', justifyContent: 'space-between', alignItems: 'center', mb: 2, pb: 2, borderBottom: `1px solid ${alpha(SLATE[200], 0.5)}` }}>
                <Box sx={{ display: 'flex', alignItems: 'center', gap: 1 }}>
                  <Box sx={{ color: FILE_COLORS[selectedFileInfo.file_type] || SLATE[400] }}>
                    {FILE_ICONS[selectedFileInfo.file_type] || <InsertDriveFileIcon />}
                  </Box>
                  <Box>
                    <Typography variant="subtitle2" sx={{ fontWeight: 600 }}>
                      {selectedFile.split('/').pop()}
                    </Typography>
                    <Typography variant="caption" color="text.secondary">
                      {(selectedFileInfo.file_size / 1024).toFixed(1)} KB · {selectedFileInfo.file_type?.toUpperCase()}
                    </Typography>
                  </Box>
                </Box>
                <Button
                  variant="outlined"
                  size="small"
                  startIcon={<DownloadIcon />}
                  href={getFileUrl(selectedFile)}
                  download
                  sx={{ borderRadius: 2 }}
                >
                  下载
                </Button>
              </Box>

              {/* Content */}
              {selectedFileInfo.file_type?.match(/^(png|jpg|svg|pdf)$/) ? (
                <Box
                  component="img"
                  src={getFileUrl(selectedFile)}
                  sx={{ maxWidth: '100%', borderRadius: 2 }}
                  alt={selectedFile.split('/').pop()}
                />
              ) : selectedFileInfo.file_type === 'html' ? (
                <Box
                  component="iframe"
                  src={getFileUrl(selectedFile)}
                  sx={{ width: '100%', height: '100%', border: 'none', borderRadius: 2 }}                />
              ) : (
                <Box sx={{ textAlign: 'center', mt: 8, color: 'text.secondary' }}>
                  <TableChartIcon sx={{ fontSize: 48, mb: 2, color: alpha(INDIGO[400], 0.5) }} />
                  <Typography gutterBottom>
                    表格数据文件 — 请在 Excel 中打开查看
                  </Typography>
                  <Button
                    variant="contained"
                    size="small"
                    href={getFileUrl(selectedFile)}
                    download
                    sx={{ mt: 1 }}
                  >
                    下载 {selectedFile.split('/').pop()}
                  </Button>
                </Box>
              )}
            </>
          ) : (
            <Box sx={{ textAlign: 'center', mt: 12, color: 'text.disabled' }}>
              <FolderOpenIcon sx={{ fontSize: 56, mb: 2, opacity: 0.3 }} />
              <Typography variant="body1">选择左侧文件查看内容</Typography>
              <Typography variant="body2" sx={{ mt: 0.5 }}>
                {totalFiles} 个文件可用
              </Typography>
            </Box>
          )}
        </Paper>
      </Box>
    </Box>
  )
}
