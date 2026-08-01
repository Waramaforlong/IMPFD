import { describe, it, expect, vi } from 'vitest'
import { render, screen } from '@testing-library/react'
import { MemoryRouter } from 'react-router-dom'
import { ThemeProvider } from '@mui/material'
import { QueryClient, QueryClientProvider } from '@tanstack/react-query'
import App from '../App'
import theme from '../theme'

// Mock react-markdown
vi.mock('react-markdown', () => ({
  default: ({ children }: { children: string }) => <div>{children}</div>,
}))

// Mock API client
vi.mock('../api/client', () => ({
  default: {
    post: vi.fn(),
    get: vi.fn().mockResolvedValue({ data: {} }),
  },
}))

function renderApp(initialRoute = '/') {
  const queryClient = new QueryClient({
    defaultOptions: { queries: { retry: false } },
  })
  return render(
    <QueryClientProvider client={queryClient}>
      <ThemeProvider theme={theme}>
        <MemoryRouter initialEntries={[initialRoute]}>
          <App />
        </MemoryRouter>
      </ThemeProvider>
    </QueryClientProvider>
  )
}

describe('App Routing', () => {
  it('renders ChatPage at /', () => {
    renderApp('/')
    // Welcome hero should be visible on ChatPage
    expect(screen.getByText('统一组学 AI 助手')).toBeInTheDocument()
  })

  it('renders DashboardPage at /dashboard', () => {
    renderApp('/dashboard')    // "任务仪表板" appears in both sidebar nav and page title — use getAllByText
    const elements = screen.getAllByText('任务仪表板')
    expect(elements.length).toBeGreaterThanOrEqual(2)
    // The page h5 heading should be present
    const heading = elements.find(el => el.tagName === 'H5')
    expect(heading).toBeInTheDocument()
  })

  it('renders ResultsPage at /results', () => {
    renderApp('/results')
    // "结果浏览" appears in both sidebar nav and page title
    const elements = screen.getAllByText('结果浏览')
    expect(elements.length).toBeGreaterThanOrEqual(2)
    const heading = elements.find(el => el.tagName === 'H5')
    expect(heading).toBeInTheDocument()
  })

  it('renders SettingsPage at /settings', () => {
    renderApp('/settings')
    expect(screen.getByText('系统设置')).toBeInTheDocument()
  })

  it('renders sidebar navigation on all pages', () => {
    renderApp('/')
    expect(screen.getByText('AI 对话')).toBeInTheDocument()
    expect(screen.getByText('任务仪表板')).toBeInTheDocument()
    expect(screen.getByText('设置')).toBeInTheDocument()
  })
})
