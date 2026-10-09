# Unified Fungal Multi-Omics Workflow — AI Assistant

AI-powered web assistant for automated multi-omics analysis of fungal development.

## 快速开始 / Quick Start

### 前置条件
- **Docker** 和 **Docker Compose** (v2+)
- **NVIDIA GPU** (推荐, 用于加速 LLM 推理; CPU 模式也可运行)
- 至少 **16 GB RAM** (推荐 32 GB)
- 约 **20 GB 磁盘空间** (模型 + 数据)

### 1. 克隆并进入目录

```bash
cd unified_omics_workflow/ai_assistant
```

### 2. 配置环境变量

```bash
cp .env.example .env
# 编辑 .env 修改模型或其他配置
```

### 3. 启动所有服务

```bash
docker-compose up -d
```

首次启动会：
1. 拉取 Ollama 镜像并启动服务
2. 自动下载 `qwen2.5:14b` 模型 (约 8GB，需要几分钟)
3. 启动 FastAPI 后端、Celery worker、Redis、React 前端、Nginx

### 4. 访问

- **主入口**: http://localhost:8080 (Nginx 统一入口)
- **从其他设备访问**: http://<你的服务器IP>:8080
- API 文档: http://localhost:8000/docs (Swagger UI)

### 5. 使用

在聊天页面中用自然语言下达分析指令：
```
帮我运行转录组分析，数据在 /data/rna-seq，参考基因组在 /data/genome
```

AI 会自动：
1. 理解你的意图
2. 检查参数完整性
3. 构建并执行 `run_workflow.sh` 命令
4. 实时返回分析进度
5. 完成后提供结果浏览

## 架构概览

```
┌─────────────────────────────────────────────────┐
│                Docker Compose                    │
│  ┌──────────┐  ┌──────────┐  ┌──────────────┐  │
│  │  Ollama  │  │  FastAPI  │  │  React 前端    │  │
│  │ :11434   │  │  :8000    │  │  :3000        │  │
│  └──────────┘  └─────┬────┘  └──────────────┘  │
│                      │                           │
│              ┌───────┴──────┐                   │
│              │  Redis :6379  │                   │
│              │  Celery Worker │                   │
│              └───────┬──────┘                   │
│                      │                           │
│              ┌───────┴──────┐                   │
│              │ run_workflow │  ← 现有管道        │
│              │     .sh      │                   │
│              └──────────────┘                   │
│                      │                           │
│              ┌───────┴──────┐                   │
│              │  Nginx :8080 │  ← 统一入口        │
│              └──────────────┘                   │
└─────────────────────────────────────────────────┘
```

## 服务说明

| 服务 | 端口 | 说明 |
|------|------|------|
| Nginx | 8080 | 反向代理, 统一入口 |
| FastAPI | 8000 | REST API + WebSocket |
| Ollama | 11434 | LLM 推理服务 |
| Redis | 6379 | Celery 任务队列 |
| Celery Worker | — | 异步执行分析管道 |
| React Frontend | 3000 | Web 界面 |

## 可用的 AI 命令示例

| 中文 | English |
|------|---------|
| 运行转录组分析 | Run transcriptome analysis |
| 列出任务的结果文件清单 | List the result files of a job |
| 读取结果文件内容（如差异表达表前几行） | Read a result file (e.g. top rows of a DE table) |
| 列出可用模块 | List available modules |
| 查看任务状态 | Check job status |
| 做代谢组差异分析 | Run differential metabolomics |
| 整合转录组和代谢组结果 | Integrate transcriptome and metabolome |
| KEGG 通路富集分析 | KEGG pathway enrichment |

> 说明：助手回答涉及具体数值时，会先列出结果文件清单（query_results），
> 再用 get_file_content 读取文件真实内容后作答；无法取得数据时会如实说明，
> 不会凭记忆给出数值。

## 管理命令

```bash
# 查看日志
docker-compose logs -f backend

# 重启服务
docker-compose restart backend

# 拉取新模型
docker exec -it ai_assistant_ollama_1 ollama pull qwen2.5:7b

# 查看可用模型
docker exec -it ai_assistant_ollama_1 ollama list

# 停止所有服务
docker-compose down

# 完全清理（包括数据卷）
docker-compose down -v
```

## 选择模型

在设置页面或 `.env` 中修改 `OLLAMA_MODEL`:

| 模型 | 大小 | GPU 显存 | 适用场景 |
|------|------|---------|---------|
| qwen2.5:14b | 8.5 GB | 10 GB | **推荐** — 中英文最佳 |
| qwen2.5:7b | 4.4 GB | 6 GB | 资源受限 |
| llama3.1:8b | 4.7 GB | 6 GB | 英文为主 |
| deepseek-coder-v2:16b | 9.5 GB | 12 GB | 代码+分析 |

## 网络配置

从 Windows 设备访问:
1. 确保 Linux 服务器防火墙开放 8080 端口:
   ```bash
   sudo ufw allow 8080
   ```
2. 在 Windows 浏览器中访问: `http://<linux-server-ip>:8080`

## 目录结构

```
ai_assistant/
├── docker-compose.yml       # 编排配置
├── .env.example             # 环境变量模板
├── README.md                # 本文档
├── backend/                 # FastAPI 后端
│   ├── Dockerfile
│   ├── pyproject.toml
│   └── app/
│       ├── main.py          # 入口
│       ├── config.py        # 配置
│       ├── database.py      # 数据库
│       ├── models/          # ORM 模型
│       ├── schemas/         # Pydantic 模式
│       ├── api/             # REST 端点
│       ├── agent/           # AI 智能体
│       │   ├── agent.py
│       │   ├── llm_client.py
│       │   ├── prompts/     # 系统提示词
│       │   └── tools/       # 6 个工具
│       ├── services/        # 业务逻辑
│       ├── tasks/           # Celery 任务
│       └── websocket/       # WebSocket
├── frontend/                # React 前端
│   ├── Dockerfile
│   ├── package.json
│   └── src/
└── nginx/                   # Nginx 配置
    ├── Dockerfile
    └── nginx.conf
```

## 注意事项

1. **原有脚本不会被修改** — AI 助手通过 CLI 接口调用 `run_workflow.sh`
2. **大数据文件上传** — Nginx 配置了 10GB 的 client_max_body_size
3. **安全** — 默认 CORS 允许所有来源，生产环境请限制
4. **GPU 支持** — docker-compose.yml 中的 Ollama 和 Celery 配置了 NVIDIA GPU，如无 GPU 请删除 `deploy.resources` 部分
