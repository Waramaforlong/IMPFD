import { useState } from 'react'
import { Outlet } from 'react-router-dom'
import {
  AppBar, Toolbar, Typography, Drawer, List, ListItemButton,
  ListItemIcon, ListItemText, Box, useMediaQuery, useTheme,
  IconButton, alpha, Divider,
} from '@mui/material'
import ChatIcon from '@mui/icons-material/Chat'
import DashboardIcon from '@mui/icons-material/Dashboard'
import FolderOpenIcon from '@mui/icons-material/FolderOpen'
import SettingsIcon from '@mui/icons-material/Settings'
import MenuIcon from '@mui/icons-material/Menu'
import BiotechIcon from '@mui/icons-material/Biotech'
import { useNavigate, useLocation } from 'react-router-dom'
import { EMERALD, INDIGO } from '../../theme'

const DRAWER_WIDTH = 260

const NAV_ITEMS = [
  { label: 'AI 对话', icon: <ChatIcon />, path: '/' },
  { label: '任务仪表板', icon: <DashboardIcon />, path: '/dashboard' },
  { label: '结果浏览', icon: <FolderOpenIcon />, path: '/results' },
  { label: '设置', icon: <SettingsIcon />, path: '/settings' },
]

export default function AppLayout() {
  const theme = useTheme()
  const isMobile = useMediaQuery(theme.breakpoints.down('md'))
  const [mobileOpen, setMobileOpen] = useState(false)
  const navigate = useNavigate()
  const location = useLocation()

  const isActive = (path: string) =>
    path === '/' ? location.pathname === '/' : location.pathname.startsWith(path)

  const drawer = (
    <Box sx={{ height: '100%', display: 'flex', flexDirection: 'column' }}>
      {/* Brand header */}
      <Box
        sx={{
          px: 2.5,
          pt: 3,
          pb: 2,
          display: 'flex',
          alignItems: 'center',          gap: 1.5,
        }}
      >
        <Box
          sx={{
            width: 42,
            height: 42,
            borderRadius: 3,
            background: `linear-gradient(135deg, ${EMERALD[500]}, ${EMERALD[700]})`,
            display: 'flex',
            alignItems: 'center',
            justifyContent: 'center',
            boxShadow: `0 4px 12px ${alpha(EMERALD[600], 0.35)}`,
          }}
        >
          <BiotechIcon sx={{ color: '#fff', fontSize: 22 }} />
        </Box>
        <Box>
          <Typography variant="subtitle1" sx={{ fontWeight: 700, lineHeight: 1.2, color: 'text.primary' }}>
            Omics AI
          </Typography>
          <Typography variant="caption" sx={{ color: 'text.secondary', fontSize: 11 }}>
            统一组学工作流
          </Typography>
        </Box>
      </Box>

      <Divider sx={{ mx: 2, borderColor: alpha(EMERALD[200], 0.3) }} />

      {/* Navigation */}
      <List sx={{ flex: 1, px: 1.5, py: 2 }}>
        {NAV_ITEMS.map((item) => {
          const active = isActive(item.path)
          return (
            <ListItemButton
              key={item.path}
              selected={active}
              onClick={() => {
                navigate(item.path)
                if (isMobile) setMobileOpen(false)
              }}
              sx={{
                py: 1.2,
                mb: 0.5,
                position: 'relative',                overflow: 'hidden',
                '&::before': active
                  ? {
                      content: '""',
                      position: 'absolute',
                      left: 0,
                      top: '50%',
                      transform: 'translateY(-50%)',
                      width: 3,
                      height: 24,
                      borderRadius: '0 3px 3px 0',
                      background: `linear-gradient(180deg, ${EMERALD[500]}, ${EMERALD[700]})`,
                    }
                  : undefined,
              }}
            >
              <ListItemIcon
                sx={{
                  minWidth: 40,
                  color: active ? EMERALD[600] : 'text.secondary',
                  transition: 'color 0.2s',
                }}
              >
                {item.icon}
              </ListItemIcon>
              <ListItemText
                primary={item.label}
                primaryTypographyProps={{
                  fontSize: 14,
                  fontWeight: active ? 600 : 400,
                }}
              />
              {active && (
                <Box
                  sx={{
                    width: 6,
                    height: 6,
                    borderRadius: '50%',
                    bgcolor: EMERALD[500],
                  }}
                />
              )}
            </ListItemButton>
          )
        })}      </List>

      {/* Footer */}
      <Box sx={{ px: 3, py: 2, borderTop: `1px solid ${alpha(EMERALD[200], 0.2)}` }}>
        <Typography
          variant="caption"
          sx={{ color: 'text.disabled', fontSize: 11, display: 'block', textAlign: 'center' }}
        >
          Fungal Multi-Omics v3.1
        </Typography>
      </Box>
    </Box>
  )

  const sidebarBg = `linear-gradient(180deg, #FFFFFF 0%, ${alpha(EMERALD[50], 0.4)} 40%, ${alpha(INDIGO[50], 0.2)} 100%)`

  return (
    <Box sx={{ display: 'flex', minHeight: '100vh' }}>
      {/* Mobile AppBar */}
      {isMobile && (
        <AppBar
          position="fixed"
          sx={{
            background: `linear-gradient(135deg, ${EMERALD[700]}, ${EMERALD[900]})`,
            boxShadow: `0 2px 12px ${alpha(EMERALD[900], 0.3)}`,
          }}
        >
          <Toolbar>
            <IconButton color="inherit" edge="start" onClick={() => setMobileOpen(!mobileOpen)} sx={{ mr: 2 }}>
              <MenuIcon />
            </IconButton>
            <BiotechIcon sx={{ mr: 1.5 }} />
            <Typography variant="h6" noWrap sx={{ fontWeight: 600 }}>
              统一组学 AI 助手
            </Typography>
          </Toolbar>
        </AppBar>
      )}

      {/* Desktop Sidebar */}
      {!isMobile && (
        <Drawer
          variant="permanent"
          sx={{
            width: DRAWER_WIDTH,            '& .MuiDrawer-paper': {
              width: DRAWER_WIDTH,
              boxSizing: 'border-box',
              background: sidebarBg,
              borderRight: `1px solid ${alpha(EMERALD[100], 0.5)}`,
            },
          }}
        >
          {drawer}
        </Drawer>
      )}

      {/* Mobile Drawer */}
      <Drawer
        variant="temporary"
        open={mobileOpen}
        onClose={() => setMobileOpen(false)}
        sx={{
          '& .MuiDrawer-paper': {
            width: DRAWER_WIDTH,
            background: sidebarBg,
          },
        }}
      >
        {drawer}
      </Drawer>

      {/* Main content */}
      <Box
        component="main"
        sx={{
          flexGrow: 1,
          p: { xs: 2, md: 4 },
          mt: isMobile ? 8 : 0,
          width: isMobile ? '100%' : `calc(100% - ${DRAWER_WIDTH}px)`,
          minHeight: '100vh',
          background: 'transparent',
        }}
      >
        <Outlet />
      </Box>
    </Box>
  )
}
