import axios from 'axios'

const API_BASE = '/api/v1'

const api = axios.create({
  baseURL: API_BASE,
  timeout: 300_000, // 5 min for long requests
  headers: { 'Content-Type': 'application/json' },
})

export default api
