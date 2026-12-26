"""Download each paper's source from arXiv, slowly, and keep the sentences where the authors say something is open.

Usage: python extract.py PAPERS.jsonl OUT.jsonl CACHE_DIR [limit]
Nothing downloaded is ever run. It's read as text only."""
import gzip, io, json, os, re, sys, tarfile, time, urllib.request

CUE = re.compile(r"""open\s+(?:problem|question|issue)|(?:remain|is|are)s?\s+(?:still\s+|yet\s+|largely\s+|an?\s+)*(?:open|unclear|unknown|unsolved|unresolved|unproven|elusive|mysterious|poorly\s+understood)\b(?!\s+(?:set|sub|string|cover|ball|neighbo|interval|system|quantum\s+system|source|access|universe|channel|sector|inflation|and\s+(?:closed|dense|connected)|region|cluster|circle|triangle))|remains?\s+to\s+be\s+(?:\w+\s+)?(?:seen|understood|shown|proven|proved|established|determined|explored|clarified)
|(?:not|never)\s+(?:yet\s+)?(?:been\s+)?(?:known|understood|proven|proved|established|settled|resolved)\b|(?:for|to|in)\s+future\s+(?:work|research|stud|investigation)|would\s+be\s+(?:very\s+|extremely\s+|highly\s+|particularly\s+|also\s+)*(?:interesting|important|valuable|desirable|worthwhile|fascinating)\s+to|no\s+(?:known\s+)?(?:proof|general\s+proof|satisfactory|complete\s+understanding)|we\s+do\s+not\s+(?:yet\s+)?know|(?:outstanding|unsolved|longstanding|long-standing|major|key)\s+(?:open\s+)?(?:problem|question|puzzle|challenge)|we\s+conjecture""", re.I | re.X)

def source(a, cache):
    p = os.path.join(cache, a.replace("/", "_") + ".tex.gz")  # only the text is kept, not the figures
    if os.path.exists(p): return gzip.open(p, "rt", encoding="utf8").read(), ""
    time.sleep(3)
    try: b = urllib.request.urlopen(urllib.request.Request(f"https://export.arxiv.org/e-print/{a}", headers={"User-Agent": "python-urllib"}), timeout=60).read(60_000_000)
    except Exception as e: return "", f"download failed: {e}"
    if b[:4] == b"%PDF": return "", "PDF only"
    try: b = gzip.decompress(b)
    except Exception: pass
    try:
        t = tarfile.open(fileobj=io.BytesIO(b)); parts = [t.extractfile(m).read(5_000_000) for m in t.getmembers() if m.isfile() and m.name.lower().endswith((".tex", ".ltx"))]
        b = b"\n\n".join(sorted(parts, key=lambda x: b"\\begin{document}" not in x))
    except tarfile.TarError: pass
    text = b.decode("utf8", "replace")
    with gzip.open(p, "wt", encoding="utf8") as f: f.write(text)
    return text, ""

def sentences(tex):
    tex = re.sub(r"(?<!\\)%.*", "", tex); tex = re.split(r"\\begin\{thebibliography\}", tex)[0]
    pos, where = [], [(m.start(), re.sub(r"\\[a-zA-Z]+|[{}$]", "", m[1]).strip()) for m in re.finditer(r"\\(?:sub)*section\*?\s*(?:\[[^\]]*\])?\{([^\n]*?)\}", tex)]
    clean = lambda s: re.sub(r"\s+", " ", re.sub(r"\\(?:emph|textit|textbf|it|em|bf|text)\b\s*", "", re.sub(r"~?\\(?:cite\w*|label|ref|eqref|footnote)\s*(?:\[[^\]]*\])*\{[^}]*\}", "", s))).replace("~", " ").strip(" {}")
    cuts = [m.end() for m in re.finditer(r"(?<=[a-z0-9\)\}\]\$'])[.?!](?=\s+[A-Z\\\(])|\n\s*\n|\\item", tex)]
    a, out = 0, []
    for c in cuts + [len(tex)]: out.append((a, tex[a:c])); a = c
    for k, (i, s) in enumerate(out):
        if CUE.search(re.sub(r"\s+", " ", s)) and 40 < len(clean(s)) < 700:
            sec = [w for p, w in where if p <= i]
            yield dict(where=sec[-1] if sec else "Abstract or front matter", before=clean(out[k-1][1])[-300:] if k else "", quote=clean(s), after=clean(out[k+1][1])[:300] if k + 1 < len(out) else "")

if __name__ == "__main__":
    papers = [json.loads(l) for l in open(sys.argv[1])][: int(sys.argv[4]) if len(sys.argv) > 4 else None]
    cache = sys.argv[3]; os.makedirs(cache, exist_ok=True); done = set()
    if os.path.exists(sys.argv[2]): done = {json.loads(l)["arxiv"] for l in open(sys.argv[2])}
    with open(sys.argv[2], "a") as f:
        for p in papers:
            if p["arxiv"] in done: continue
            tex, err = source(p["arxiv"], cache)
            try: hits = list(sentences(tex))
            except Exception as e: hits, err = [], f"parse failed: {e}"
            f.write(json.dumps({**p, "error": err, "hits": hits}, ensure_ascii=False) + "\n"); f.flush()
