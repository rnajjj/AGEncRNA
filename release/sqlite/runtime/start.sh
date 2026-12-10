#!/bin/sh
set -eu
RELEASE_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec "${PYTHON:-python3}" "$RELEASE_DIR/launch.py" start "$@"
