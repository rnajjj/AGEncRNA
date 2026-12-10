#!/bin/bash
# entrypoint.sh

echo "Waiting for MySQL to be ready..."

# Loop until the MySQL service is listening on port 3306
while ! nc -z db 3306; do
  sleep 1 # retry every 1 second
done

echo "MySQL is up - running migrations..."
# Run Django database migrations only after the database is ready
python manage.py migrate --no-input

echo "Collecting static files..."
python manage.py collectstatic --no-input

echo "Starting Django Server..."
# Replace the current shell process with the Django server process
exec "$@"