"""Local-only overrides; the existing deployment settings remain untouched."""
import os
import json
from pathlib import Path

from ncRNAdatabase.settings import *  # noqa: F403

ENV_DIR = Path(__file__).resolve().parent
_local = json.loads((ENV_DIR / "runtime" / "credentials.json").read_text(encoding="utf-8"))
DEBUG = True
SECRET_KEY = _local["django_secret_key"]
ALLOWED_HOSTS = ["127.0.0.1", "localhost", "testserver"]
DATABASES = {
    "default": {
        "ENGINE": "django.db.backends.mysql",
        "NAME": _local["database"],
        "USER": _local["user"],
        "PASSWORD": _local["password"],
        "HOST": "127.0.0.1",
        "PORT": str(_local["mysql_port"]),
        "OPTIONS": {"charset": "utf8mb4"},
    }
}
STATICFILES_DIRS = [Path(os.environ["AGENCRNA_ROOT"]).resolve() / "ncRNAdatabase" / "static"]
STATIC_ROOT = ENV_DIR / "runtime" / "staticfiles"
STATIC_URL = "/agencrna/static/"

# Enable the package importer only for this independent local MySQL instance.
DATABASES["default"]["TEST"] = {"NAME": "test_ncrna_local"}
WEBSITE_IMPORT_DATABASE_NAMES = ("ncrna_local", "test_ncrna_local")
WEBSITE_IMPORT_HOST = "127.0.0.1"
WEBSITE_IMPORT_PORT = 3307
WEBSITE_IMPORT_DATADIR = ENV_DIR / "runtime" / "mysql-data"
WEBSITE_IMPORT_LOG = Path(os.environ["AGENCRNA_ROOT"]).resolve() / "change.log"
WEBSITE_IMPORT_REPORT_DIR = ENV_DIR / "reports"
