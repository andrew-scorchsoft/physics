"""Small regression test for the result archive reader and original append order."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from registry_io import load


def record(ident):
    return f'[[result]]\nid = "{ident}"\nclaim = "preserved"\n'


with TemporaryDirectory() as directory:
    root = Path(directory)
    reg = root / "registry"
    reg.mkdir()
    live = reg / "results.toml"
    live.write_text(record("R12") + record("R3") + record("R11"))
    old = load("results", root)
    (reg / "results-archive-0002.toml").write_text(record("R3"))
    (reg / "results-archive-0001.toml").write_text(record("R12"))
    live.write_text(record("R11"))
    assert load("results", root) == old  # sequence, not ID or creation order
    live.write_text(record("R12"))
    try:
        load("results", root)
    except ValueError as error:
        assert "duplicate" in str(error)
    else:
        raise AssertionError("duplicate archive/live result was accepted")
    live.write_text("# empty append file\n")
    assert [row["id"] for row in load("results", root)["result"]] == ["R12", "R3"]
    (reg / "results-archive-0003.toml").write_text("[[wrong]]\nid = 'R9'\n")
    try:
        load("results", root)
    except ValueError as error:
        assert "expected" in str(error)
    else:
        raise AssertionError("invalid archive table was silently ignored")
    (reg / "results-archive-0003.toml").unlink()
    (reg / "results-archive-0004.toml").write_text(record("R9"))
    try:
        load("results", root)
    except ValueError as error:
        assert "consecutive" in str(error)
    else:
        raise AssertionError("missing archive was silently accepted")
    (reg / "results-archive-0004.toml").unlink()
    (reg / "results-archive-0003.toml").write_text("# unexpectedly empty\n")
    try:
        load("results", root)
    except ValueError as error:
        assert "empty result archive" in str(error)
    else:
        raise AssertionError("empty archive was silently accepted")
print("Registry archives: legacy, ordered merge, empty tail, duplicate and schema checks pass.")
