"""Run existing Django commands with the independent local database."""
import os
from pathlib import Path
import sys

sys.dont_write_bytecode = True
ENV_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(Path(os.environ["AGENCRNA_ROOT"]).resolve() / "ncRNAdatabase"))
os.environ["DJANGO_SETTINGS_MODULE"] = "local_settings"
# Existing views print Chinese diagnostics. Redirected Windows stdout may use
# cp1252, which otherwise turns a valid API request into UnicodeEncodeError.
for _stream in (sys.stdout, sys.stderr):
    if hasattr(_stream, "reconfigure"):
        _stream.reconfigure(encoding="utf-8")

if __name__ == "__main__":
    if any(arg.startswith("--settings") for arg in sys.argv[1:]):
        raise SystemExit("This launcher only permits local_settings.")
    from django.core.management import execute_from_command_line

    execute_from_command_line(sys.argv)
