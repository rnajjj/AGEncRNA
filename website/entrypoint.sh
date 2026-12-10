#!/bin/bash
# entrypoint.sh

echo "Waiting for MySQL to be ready..."

# 循环检查MySQL服务是否在3306端口开放
while ! nc -z db 3306; do
  sleep 1 # 每隔1秒重试
done

echo "MySQL is up - running migrations..."
# 确保数据库就绪后，再执行Django数据库迁移
python manage.py migrate --no-input

echo "Collecting static files..."
python manage.py collectstatic --no-input

echo "Starting Django Server..."
# 替换当前的shell进程为Django服务器进程
exec "$@"