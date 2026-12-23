"""Start Label Studio for the Phase 2 gold annotation, with error reporting and analytics off.

Run from the repository root with the annotation environment (not the pipeline .venv):
    .venv-ls\\Scripts\\python docs\\annotation\\start_label_studio.py
Then open http://localhost:8080 in a browser. Stop with Ctrl+C.

Label Studio by default sends error reports (including personal data) to Sentry and usage
analytics to its developers. The empty settings below turn both off; they are set here rather
than in the shell because PowerShell deletes a variable that is set to an empty string.
Annotations are stored in data/label_studio/ (gitignored); back it up with the JSON export.
"""
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
os.environ["SENTRY_DSN"] = ""
os.environ["FRONTEND_SENTRY_DSN"] = ""
os.environ["COLLECT_ANALYTICS"] = "false"
os.environ.setdefault("LABEL_STUDIO_BASE_DATA_DIR", str(ROOT / "data" / "label_studio"))

from label_studio.server import main  # noqa: E402

sys.argv = ["label-studio", "start", "--port", os.environ.get("LS_PORT", "8080")] + sys.argv[1:]
main()
