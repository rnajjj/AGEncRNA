"""Build-only writable settings; never imported by the serving application."""
import os
from pathlib import Path

from config.settings import *  # noqa: F403

_build_release = Path(os.environ["AGENCRNA_BUILD_RELEASE"]).resolve()
if Path(RELEASE_ROOT).resolve() != _build_release:  # noqa: F405
    raise RuntimeError("Build settings resolved a different release application")
DATABASES = {"default": {
    "ENGINE": "django.db.backends.sqlite3",
    "NAME": str(_build_release / "data" / "atlas.build.sqlite3"),
    "OPTIONS": {"timeout": 60},
    "CONN_MAX_AGE": 0,
}}
DEBUG = False
