import { createTheme, alpha } from '@mui/material/styles'

// ── Sophisticated bio-science palette ─────────────────────────────────
const EMERALD = {
  50: '#ECFDF5',
  100: '#D1FAE5',
  200: '#A7F3D0',
  300: '#6EE7B7',
  400: '#34D399',
  500: '#10B981',
  600: '#059669',
  700: '#047857',
  800: '#065F46',
  900: '#064E3B',
}

const INDIGO = {
  50: '#EEF2FF',
  100: '#E0E7FF',
  200: '#C7D2FE',
  300: '#A5B4FC',
  400: '#818CF8',
  500: '#6366F1',
  600: '#4F46E5',
  700: '#4338CA',
  800: '#3730A3',
  900: '#312E81',
}

const SLATE = {
  50: '#F8FAFC',
  100: '#F1F5F9',
  200: '#E2E8F0',
  300: '#CBD5E1',
  400: '#94A3B8',
  500: '#64748B',
  600: '#475569',
  700: '#334155',
  800: '#1E293B',
  900: '#0F172A',
}

const theme = createTheme({
  palette: {
    primary: {      main: EMERALD[600],
      light: EMERALD[400],
      dark: EMERALD[800],
      contrastText: '#FFFFFF',
    },
    secondary: {
      main: INDIGO[500],
      light: INDIGO[300],
      dark: INDIGO[700],
      contrastText: '#FFFFFF',
    },
    background: {
      default: SLATE[50],
      paper: '#FFFFFF',
    },
    text: {
      primary: SLATE[800],
      secondary: SLATE[500],
      disabled: SLATE[400],
    },
    divider: alpha(SLATE[300], 0.6),
  },

  typography: {
    fontFamily: [
      'Inter',
      '-apple-system',
      'BlinkMacSystemFont',
      '"Segoe UI"',
      'Roboto',
      '"Noto Sans SC"',
      '"PingFang SC"',
      '"Microsoft YaHei"',
      '"Helvetica Neue"',
      'Arial',
      'sans-serif',
    ].join(','),
    h4: { fontWeight: 700, letterSpacing: '-0.02em' },
    h5: { fontWeight: 700, letterSpacing: '-0.01em' },
    h6: { fontWeight: 600, letterSpacing: '-0.005em' },
    subtitle1: { fontWeight: 500, color: SLATE[600] },
    body1: { lineHeight: 1.7 },
    body2: { lineHeight: 1.65 },
    button: { fontWeight: 600, letterSpacing: '0.01em' },
  },
  shape: { borderRadius: 12 },

  shadows: [
    'none',
    `0 1px 2px ${alpha(SLATE[900], 0.04)}`,
    `0 1px 3px ${alpha(SLATE[900], 0.06)}, 0 1px 2px ${alpha(SLATE[900], 0.04)}`,
    `0 4px 6px -1px ${alpha(SLATE[900], 0.06)}, 0 2px 4px -2px ${alpha(SLATE[900], 0.04)}`,
    `0 10px 15px -3px ${alpha(SLATE[900], 0.08)}, 0 4px 6px -4px ${alpha(SLATE[900], 0.04)}`,
    `0 20px 25px -5px ${alpha(SLATE[900], 0.08)}, 0 8px 10px -6px ${alpha(SLATE[900], 0.04)}`,
    `0 25px 50px -12px ${alpha(SLATE[900], 0.16)}`,
    `0 25px 50px -12px ${alpha(SLATE[900], 0.2)}`,
    // ... keep larger shadows
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
    `0 35px 60px -12px ${alpha(SLATE[900], 0.24)}`,
  ] as any,

  components: {
    MuiCssBaseline: {
      styleOverrides: {
        body: {
          background: `linear-gradient(135deg, ${SLATE[50]} 0%, ${alpha(EMERALD[50], 0.5)} 50%, ${alpha(INDIGO[50], 0.3)} 100%)`,
          backgroundAttachment: 'fixed',
          minHeight: '100vh',
        },
      },
    },

    MuiButton: {
      styleOverrides: {        root: {
          textTransform: 'none',
          fontWeight: 600,
          borderRadius: 10,
          padding: '8px 20px',
          transition: 'all 0.2s ease',
        },
        contained: {
          boxShadow: `0 1px 3px ${alpha(SLATE[900], 0.1)}`,
          '&:hover': {
            boxShadow: `0 4px 12px ${alpha(EMERALD[600], 0.3)}`,
            transform: 'translateY(-1px)',
          },
        },
        outlined: {
          borderWidth: 1.5,
          '&:hover': {
            borderWidth: 1.5,
            backgroundColor: alpha(EMERALD[600], 0.04),
          },
        },
      },
    },

    MuiCard: {
      styleOverrides: {
        root: {
          borderRadius: 16,
          boxShadow: `0 1px 3px ${alpha(SLATE[900], 0.06)}, 0 1px 2px ${alpha(SLATE[900], 0.04)}`,
          border: `1px solid ${alpha(SLATE[200], 0.5)}`,
          transition: 'box-shadow 0.3s ease, transform 0.2s ease',
          '&:hover': {
            boxShadow: `0 10px 25px -5px ${alpha(SLATE[900], 0.08)}, 0 4px 6px -4px ${alpha(SLATE[900], 0.04)}`,
          },
        },
      },
    },

    MuiCardContent: {
      styleOverrides: {
        root: {
          padding: 24,
          '&:last-child': { paddingBottom: 24 },
        },
      },    },

    MuiPaper: {
      styleOverrides: {
        root: {
          backgroundImage: 'none',
        },
        outlined: {
          borderColor: alpha(SLATE[200], 0.8),
        },
      },
    },

    MuiChip: {
      styleOverrides: {
        root: {
          fontWeight: 500,
          borderRadius: 8,
        },
        outlined: {
          borderColor: alpha(SLATE[300], 0.7),
          '&:hover': {
            backgroundColor: alpha(EMERALD[50], 0.5),
            borderColor: EMERALD[300],
            color: EMERALD[700],
          },
        },
      },
    },

    MuiTextField: {
      styleOverrides: {
        root: {
          '& .MuiOutlinedInput-root': {
            borderRadius: 12,
            transition: 'all 0.2s ease',
            '&:hover .MuiOutlinedInput-notchedOutline': {
              borderColor: alpha(EMERALD[500], 0.5),
            },
            '&.Mui-focused .MuiOutlinedInput-notchedOutline': {
              borderWidth: 2,
              borderColor: EMERALD[500],
            },
          },
        },      },
    },

    MuiListItemButton: {
      styleOverrides: {
        root: {
          borderRadius: 10,
          margin: '2px 8px',
          transition: 'all 0.2s ease',
          '&.Mui-selected': {
            backgroundColor: alpha(EMERALD[50], 0.8),
            color: EMERALD[700],
            '&:hover': {
              backgroundColor: alpha(EMERALD[100], 0.8),
            },
            '& .MuiListItemIcon-root': {
              color: EMERALD[600],
            },
          },
        },
      },
    },

    MuiAppBar: {
      styleOverrides: {
        root: {
          backgroundImage: 'none',
          backdropFilter: 'blur(8px)',
        },
      },
    },

    MuiAlert: {
      styleOverrides: {
        root: {
          borderRadius: 12,
        },
        standardInfo: {
          backgroundColor: alpha(INDIGO[50], 0.8),
          color: INDIGO[800],
        },
        standardSuccess: {
          backgroundColor: alpha(EMERALD[50], 0.8),
          color: EMERALD[800],
        },      },
    },

    MuiLinearProgress: {
      styleOverrides: {
        root: {
          borderRadius: 4,
          height: 6,
          backgroundColor: alpha(EMERALD[100], 0.6),
        },
        bar: {
          borderRadius: 4,
          background: `linear-gradient(90deg, ${EMERALD[500]}, ${EMERALD[600]})`,
        },
      },
    },

    MuiDrawer: {
      styleOverrides: {
        paper: {
          borderRight: 'none',
        },
      },
    },

    MuiAvatar: {
      styleOverrides: {
        root: {
          fontWeight: 600,
        },
      },
    },
  },
})

export default theme
export { EMERALD, INDIGO, SLATE }
