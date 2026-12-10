"""Read-only SQLite serving settings rooted in the extracted release."""
import json
import os
from pathlib import Path

from django.core.exceptions import ImproperlyConfigured

RELEASE_ROOT = Path(os.environ["AGENCRNA_ROOT"]).resolve()
BASE_DIR = RELEASE_ROOT / 'app'
config_path = RELEASE_ROOT / '.runtime' / 'config.json'
try:
    runtime_config = json.loads(config_path.read_text(encoding='utf-8'))
except (OSError, ValueError):
    runtime_config = {}
SECRET_KEY = os.environ.get('AGENCRNA_SECRET_KEY') or runtime_config.get('secret_key', '')
if len(SECRET_KEY) < 50:
    raise ImproperlyConfigured('Run launch.py start to generate a private .runtime/config.json.')
DEBUG = False
ALLOWED_HOSTS = os.environ.get('AGENCRNA_ALLOWED_HOSTS', '').replace(',', ' ').split() or runtime_config.get(
    'allowed_hosts', ['localhost', '127.0.0.1', '[::1]'])
if not isinstance(ALLOWED_HOSTS, list) or not ALLOWED_HOSTS or any(
        not isinstance(host, str) or host == '*' or host.startswith('.') or '/' in host
        for host in ALLOWED_HOSTS):
    raise ImproperlyConfigured('AGENCRNA_ALLOWED_HOSTS must contain explicit host names or IP addresses.')

INSTALLED_APPS = ['django.contrib.contenttypes', 'django.contrib.staticfiles', 'app02.apps.App02Config']
MIDDLEWARE = [
    'django.middleware.security.SecurityMiddleware',
    'whitenoise.middleware.WhiteNoiseMiddleware',
    'django.middleware.common.CommonMiddleware',
    'django.middleware.csrf.CsrfViewMiddleware',
    'django.middleware.clickjacking.XFrameOptionsMiddleware',
]
ROOT_URLCONF = 'config.urls'
WSGI_APPLICATION = 'config.wsgi.application'
TEMPLATES = [{
    'BACKEND': 'django.template.backends.django.DjangoTemplates',
    'DIRS': [BASE_DIR / 'templates'],
    'APP_DIRS': True,
    'OPTIONS': {
        'context_processors': ['django.template.context_processors.request'],
        'builtins': ['django.templatetags.static'],
    },
}]
DATABASES = {'default': {
    'ENGINE': 'django.db.backends.sqlite3',
    'NAME': (RELEASE_ROOT / 'data' / 'atlas.sqlite3').as_uri() + '?mode=ro',
    'OPTIONS': {'uri': True, 'timeout': 30},
    'CONN_MAX_AGE': 60,
}}
WEBSITE_SOURCE_MAP = RELEASE_ROOT / 'data' / 'sample_sources.csv'
STATIC_URL = '/agencrna/static/'
STATIC_ROOT = RELEASE_ROOT / 'static'
STATICFILES_DIRS = []
WHITENOISE_AUTOREFRESH = False
WHITENOISE_USE_FINDERS = False
WHITENOISE_MAX_AGE = 3600
LANGUAGE_CODE = 'en-us'
TIME_ZONE = 'UTC'
USE_I18N = True
USE_TZ = True
DEFAULT_AUTO_FIELD = 'django.db.models.BigAutoField'
SECURE_CONTENT_TYPE_NOSNIFF = True
X_FRAME_OPTIONS = 'DENY'
