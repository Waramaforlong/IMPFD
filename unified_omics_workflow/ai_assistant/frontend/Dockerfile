# Build stage
FROM node:20-alpine AS build

WORKDIR /app

COPY package.json package-lock.json* yarn.lock* ./
RUN npm install 2>/dev/null || yarn install 2>/dev/null || true

COPY . .

# Build with Vite
RUN npm run build 2>/dev/null || npx vite build

# Serve stage — use nginx for static files
FROM nginx:alpine

COPY --from=build /app/dist /usr/share/nginx/html

# SPA routing: all routes fall back to index.html
RUN echo 'server { \
    listen 80; \
    root /usr/share/nginx/html; \
    index index.html; \
    location / { \
        try_files $uri $uri/ /index.html; \
    } \
}' > /etc/nginx/conf.d/default.conf

EXPOSE 80
