"""Check stable public direction links and complete generated detail pages."""
import re, sys, subprocess, tomllib
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / 'tools'))
import build, related

rows = tomllib.loads((ROOT / 'registry/directions.toml').read_text())['direction']
ids = {r['id'] for r in rows}
assert len(ids) == len(rows)
assert build.direction_page({'id': 'D01'}) == 'DIRECTIONS-0001-0100.md'
assert build.direction_page({'id': 'D100'}) == 'DIRECTIONS-0001-0100.md'
assert build.direction_page({'id': 'D101'}) == 'DIRECTIONS-0101-0200.md'
assert build.direction_page({'id': 'D999'}) == 'DIRECTIONS-0901-1000.md'
assert build.direction_page({'id': 'D1001'}) == 'DIRECTIONS-1001-1100.md'

index = (ROOT / 'DIRECTIONS.md').read_text()
pages = build.direction_detail_pages()
assert set(pages) == {build.direction_page(r) for r in rows}
for r in rows:
    ident = r['id'].lower()
    anchor = f'<a id="{ident}"></a>'
    page = build.direction_page(r)
    assert index.count(anchor) == 1, f"missing/duplicate old direction link: {ident}"
    assert f']({page}#{ident})' in index, f"no link to detail: {ident}"
    assert build.ref(r['id']) == f'[{r["id"]}](DIRECTIONS.md#{ident})'
    detail = pages[page]
    assert detail.count(anchor) == 1
    end = re.search(r'<a id="d\d+"></a>', detail[detail.index(anchor) + len(anchor):])
    piece = detail[detail.index(anchor):] if end is None else detail[detail.index(anchor):detail.index(anchor) + len(anchor) + end.start()]
    for key in ('title', 'question', 'why', 'first', 'kill', 'outcome', 'spark', 'closest', 'searched', 'notes'):
        if r.get(key):
            assert r[key] in piece, f"missing full {key} for {ident}"
    assert f'{r["id"]} · {r["title"]}' in piece
for page, text in pages.items():
    assert text.rstrip() + '\n' == (ROOT / page).read_text(), f"out-of-date detail {page}"
    assert len(text.encode('utf-8')) < 1_000_000
    members = set(re.findall(r'<a id="(d\d+)"></a>', text))
    assert members == {r['id'].lower() for r in rows if build.direction_page(r) == page}
assert len(index.encode('utf-8')) < 1_000_000
# Existing cheap search and active direction registry parsing must keep every ID.
assert {ident for kind, ident, *_ in related.items() if kind == 'direction'} == ids
# tools/active.py reads the line-oriented id/status pairs from the unchanged registry;
# smoke-test the same pattern without fetching a remote repository.
active = set(); last = None
for line in (ROOT / 'registry/directions.toml').read_text().splitlines():
    m = re.match(r'(id|status) = "?([^\"]*)', line)
    if m is None: continue
    key, value = m.groups()
    if key == 'id': last = value
    elif value == 'active': active.add(last)
assert active == {r['id'] for r in rows if r['status'] == 'active'}
print(f'Direction pagination: {len(rows)} stable index anchors, {len(pages)} complete pages, related and active parsers PASS')
