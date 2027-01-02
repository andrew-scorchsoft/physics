"""Canonical TOML reader, preserving append order across numbered result archives."""
from pathlib import Path
import tomllib

ROOT = Path(__file__).resolve().parents[1]

def load(name, root=ROOT):
    reg = root / "registry"
    if name != "results":
        return tomllib.loads((reg / f"{name}.toml").read_text(encoding="utf-8"))
    rows = []
    # Old monolithic repositories remain valid with zero archives. Archive
    # names use zero-padded sequence numbers and contain consecutive prefixes.
    archives = sorted(reg.glob("results-archive-*.toml"))
    expected = [f"results-archive-{i:04d}.toml" for i in range(1, len(archives) + 1)]
    if [path.name for path in archives] != expected:
        raise ValueError("result archive names must be consecutive zero-padded numbers")
    for path in [*archives, reg / "results.toml"]:
        data = tomllib.loads(path.read_text(encoding="utf-8"))
        if set(data) - {"result"} or not isinstance(data.get("result", []), list):
            raise ValueError(f"{path.name}: expected only [[result]] records")
        if path != reg / "results.toml" and not data.get("result"):
            raise ValueError(f"{path.name}: unexpectedly empty result archive")
        rows.extend(data.get("result", []))
    ids = [r["id"] for r in rows]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate result ID across registry shards")
    return {"result": rows}
