import { describe, it, expect, vi } from 'vitest'
import { render, screen, fireEvent } from '@testing-library/react'
import { MemoryRouter } from 'react-router-dom'
import { ThemeProvider } from '@mui/material'
import AppLayout from '../components/layout/AppLayout'
import theme from '../theme'

// Mock useMediaQuery to control mobile/desktop
const mockUseMediaQuery = vi.fn()
vi.mock('@mui/material', async () => {
  const actual = await vi.importActual('@mui/material')
  return {
    ...actual as any,
    useMediaQuery: (query: string) => mockUseMediaQuery(query),
  }
})

function renderLayout(initialRoute = '/') {
  return render(
    <ThemeProvider theme={theme}>
      <MemoryRouter initialEntries={[initialRoute]}>
        <AppLayout />
      </MemoryRouter>
    </ThemeProvider>
  )
}

describe('AppLayout', () => {
  beforeEach(() => {
    mockUseMediaQuery.mockReturnValue(false) // desktop by default
  })

  it('renders brand name', () => {
    renderLayout()
    expect(screen.getByText('Omics AI')).toBeInTheDocument()
    expect(screen.getByText('统一组学工作流')).toBeInTheDocument()
  })

  it('renders all navigation items', () => {
    renderLayout()
    expect(screen.getByText('AI 对话')).toBeInTheDocument()
    expect(screen.getByText('任务仪表板')).toBeInTheDocument()
    expect(screen.getByText('结果浏览')).toBeInTheDocument()
    expect(screen.getByText('设置')).toBeInTheDocument()
  })
  it('highlights active nav item', () => {
    renderLayout('/dashboard')
    const dashboardItem = screen.getByText('任务仪表板').closest('[role="button"]')
    expect(dashboardItem).toHaveClass('Mui-selected')
  })

  it('shows footer version', () => {
    renderLayout()
    expect(screen.getByText('Fungal Multi-Omics v3.1')).toBeInTheDocument()
  })

  it('renders mobile menu button when on mobile', () => {
    mockUseMediaQuery.mockReturnValue(true) // mobile
    renderLayout()
    // AppBar should be visible on mobile
    expect(screen.getByText('统一组学 AI 助手')).toBeInTheDocument()
  })

  it('opens mobile drawer when menu clicked', () => {
    mockUseMediaQuery.mockReturnValue(true)
    renderLayout()
    const menuButton = screen.getByRole('button', { name: '' }) // MenuIcon button
    fireEvent.click(menuButton)
    // Mobile drawer should be open — nav items should be visible
    expect(screen.getAllByText('AI 对话').length).toBeGreaterThanOrEqual(1)
  })
})
