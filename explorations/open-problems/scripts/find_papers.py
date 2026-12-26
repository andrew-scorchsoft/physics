"""Ask INSPIRE's public index for papers that say something is still open. Writes one JSON line per paper.

Usage: python find_papers.py OUT.jsonl [AREA ... | lists | more | deep AREA ...]"""
import json, sys, time, urllib.parse, urllib.request

TOPICS = {  # area: words that must appear in the title or abstract
    "quantum-gravity": ["quantum gravity", "asymptotic safety", "loop quantum gravity", "causal sets", "causal dynamical triangulations", "gravitational path integral"],
    "strings": ["string theory", "swampland", "supergravity", "string compactifications", "M-theory", "string landscape"],
    "holography": ["AdS CFT", "holographic entanglement entropy", "celestial holography", "de Sitter holography", "bulk reconstruction"],
    "black-holes": ["black hole information", "black hole entropy", "Hawking radiation", "cosmic censorship", "black hole singularities", "Kerr stability"],
    "gravity-quantum-tests": ["gravitationally induced entanglement", "semiclassical gravity", "graviton detection", "gravitational decoherence", "wave function collapse"],
    "unification": ["grand unification", "proton decay", "gauge coupling unification", "Pati-Salam", "family symmetry", "gauge-Higgs unification"],
    "standard-model": ["hierarchy problem", "strong CP problem", "flavor puzzle", "electroweak vacuum stability", "neutrino masses", "Higgs potential"],
    "amplitudes": ["scattering amplitudes", "S-matrix bootstrap", "positivity bounds", "double copy", "soft theorems"],
    "field-theory": ["confinement", "mass gap", "conformal bootstrap", "generalized symmetries", "chiral gauge theories lattice", "anomalies", "resurgence"],
    "dark-matter": ["dark matter", "axion", "primordial black holes", "sterile neutrino", "modified Newtonian dynamics"],
    "dark-energy": ["dark energy", "cosmological constant problem", "Hubble tension", "modified gravity"],
    "early-universe": ["inflation", "baryogenesis", "cosmological bootstrap", "primordial gravitational waves", "big bang singularity", "eternal inflation", "leptogenesis"],
    "gravitational-waves": ["gravitational waves tests of general relativity", "quasinormal modes", "neutron star equation of state", "post-Minkowskian", "black hole mergers"],
    "quantum-foundations": ["quantum foundations", "Bell nonlocality", "quantum reference frames", "contextuality", "indefinite causal order", "arrow of time"],
    "quantum-information": ["quantum error correction holography", "entanglement measures", "quantum complexity", "quantum chaos scrambling", "relativistic quantum information"],
    "mathematical-physics": ["algebraic quantum field theory", "general relativity mathematical", "topological quantum field theory", "von Neumann algebras gravity"],
    "nuclear-particle-anomalies": ["muon g-2", "neutron lifetime", "proton radius", "exotic hadrons", "neutrino anomalies"],
}
MORE = ["unification of gravity", "unified theory", "theory of everything", "noncommutative geometry standard model", "octonions", "exceptional groups", "three generations", "number of generations", "global structure standard model gauge group", "magnetic monopoles", "charge quantization", "emergent gravity", "emergent gauge", "Kaluza-Klein", "extra dimensions", "asymptotic safety matter", "asymptotic grand unification", "weak gravity conjecture", "dark dimension", "global symmetries quantum gravity", "supersymmetry breaking", "SO(10)", "E6", "heterotic standard model", "F-theory standard model", "anomaly cancellation", "spacetime and internal symmetry", "gravity as a gauge theory", "naturalness", "species scale"]  # a second pass for unification, whose first pass found mostly model building
LISTS = {"hep-th": "field-theory", "gr-qc": "quantum-gravity", "hep-ph": "standard-model", "quant-ph": "quantum-foundations", "astro-ph.CO": "early-universe", "math-ph": "mathematical-physics", "hep-lat": "field-theory", "astro-ph.HE": "gravitational-waves"}  # papers that are lists of open problems
PICKS = [  # (extra search terms, order, how many, label)
    ("de > 2022", "mostcited", 5, "recent"), ("de > 2025", "mostrecent", 4, "latest"), ("tc r and de > 2015", "mostcited", 3, "review"),
    ('fulltext "open problem" and de > 2020', "mostcited", 3, "says open"), ("de < 2016", "mostcited", 3, "older")]

def ask(q, size, sort):
    u = "https://inspirehep.net/api/literature?" + urllib.parse.urlencode(dict(q=q, size=size, sort=sort, fields="titles.title,arxiv_eprints.value,citation_count,earliest_date,authors.last_name,document_type,abstracts.value"))
    for wait in (1, 4):
        try: return json.load(urllib.request.urlopen(urllib.request.Request(u, headers={"User-Agent": "python-urllib"}), timeout=20))["hits"]["hits"]
        except Exception as e: err = e; time.sleep(wait)
    print("failed:", q, err, file=sys.stderr); return []

if __name__ == "__main__":
    out, only, seen = sys.argv[1], sys.argv[2:], {}
    if "more" in only:
        for w in MORE:
            for extra, sort, n in (("tc r and de > 2005", "mostcited", 4), ('fulltext "open problem" and de > 2017', "mostcited", 5), ('fulltext "open question" and de > 2017', "mostcited", 5), ('fulltext "open problem" and de < 2010', "mostcited", 2)):
                for h in ask(f't "{w}" and {extra}', n, sort):
                    m = h["metadata"]
                    if m.get("arxiv_eprints"): seen.setdefault(m["arxiv_eprints"][0]["value"], dict(arxiv=m["arxiv_eprints"][0]["value"], title=m["titles"][0]["title"], year=m.get("earliest_date", "")[:4], cites=m.get("citation_count", 0), first=(m.get("authors") or [{}])[0].get("last_name", ""), area="unification", topic=w, era="more"))
                time.sleep(0.35)
        with open(out, "w") as f:
            for r in seen.values(): f.write(json.dumps(r, ensure_ascii=False) + "\n")
    if "deep" in only:   # papers whose own text says something is open give several times more than papers that are only well cited
        for area, words in TOPICS.items():
            if only[1:] and area not in only[1:]: continue
            for w in words:
                for phrase, when, n in (("open problem", "de > 2018", 7), ("open question", "de > 2018", 7), ("remains open", "de > 2018", 5), ("open problem", "de < 2019", 3)):
                    for h in ask(f't "{w}" and fulltext "{phrase}" and {when}', n, "mostcited"):
                        m = h["metadata"]
                        if m.get("arxiv_eprints"): seen.setdefault(m["arxiv_eprints"][0]["value"], dict(arxiv=m["arxiv_eprints"][0]["value"], title=m["titles"][0]["title"], year=m.get("earliest_date", "")[:4], cites=m.get("citation_count", 0), first=(m.get("authors") or [{}])[0].get("last_name", ""), area=area, topic=w, era="deep"))
                    time.sleep(0.35)
            print(area, len(seen), flush=True)
            with open(out, "w") as f:
                for r in seen.values(): f.write(json.dumps(r, ensure_ascii=False) + "\n")
        raise SystemExit
    if "lists" in only:
        for cat, area in LISTS.items():
            for phrase in ("open problems", "open questions", "unsolved problems", "outstanding questions"):
                for sort, n in (("mostcited", 8), ("mostrecent", 5)):
                    for h in ask(f't "{phrase}" and primarch {cat}', n, sort):
                        m = h["metadata"]
                        if m.get("arxiv_eprints"): seen.setdefault(m["arxiv_eprints"][0]["value"], dict(arxiv=m["arxiv_eprints"][0]["value"], title=m["titles"][0]["title"], year=m.get("earliest_date", "")[:4], cites=m.get("citation_count", 0), first=(m.get("authors") or [{}])[0].get("last_name", ""), area=area, topic=phrase, era="list"))
                    time.sleep(0.35)
        with open(out, "w") as f:
            for r in seen.values(): f.write(json.dumps(r, ensure_ascii=False) + "\n")
    for area, words in TOPICS.items():
        if only and area not in only: continue
        for w in words:
            for extra, sort, n, era in PICKS:
                for h in (ask(f't "{w}" and {extra}', n, sort) or ask(f'abs "{w}" and {extra} and primarch hep-th or abs "{w}" and {extra} and primarch gr-qc', n, sort)):
                    m = h["metadata"]
                    if not m.get("arxiv_eprints"): continue
                    a = m["arxiv_eprints"][0]["value"]
                    seen.setdefault(a, dict(arxiv=a, title=m["titles"][0]["title"], year=m.get("earliest_date", "")[:4], cites=m.get("citation_count", 0), first=(m.get("authors") or [{}])[0].get("last_name", ""), area=area, topic=w, era=era))
                time.sleep(0.35)
        print(area, len(seen), flush=True)
        with open(out, "w") as f:
            for r in seen.values(): f.write(json.dumps(r, ensure_ascii=False) + "\n")
