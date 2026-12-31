"""Where the repository's pinned two-instanton sampler lives. check.py sets G49_SAMPLER because it runs in a copy."""
import os
from pathlib import Path
SAMPLER = os.environ.get("G49_SAMPLER") or str(Path(__file__).resolve().parents[3] / "papers/gravity/gravity-49/reviews/audit-v4/newmc.py")
