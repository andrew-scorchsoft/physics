"""Quote, simulate and run circuits on IonQ. Standard library only. SKILL.md beside this file explains the prices and limits.

  ionq.py status                              which machines are up, their queues and today's error rates
  ionq.py quote CIRCUITS.json --shots N       credits and dollars, from gate counts. Free. Sends no job
  ionq.py sim CIRCUITS.json --shots N         free simulator. Add --noise forte-enterprise-1 to copy that machine's faults
  ionq.py dryrun CIRCUITS.json --shots N      IonQ compiles and prices the real circuits, but doesn't run them. Free
  ionq.py run CIRCUITS.json --shots N --max-credits C --approved "who said yes, and when"     SPENDS MONEY
  ionq.py fetch JOBS.json                     collect results of an earlier sim or run
CIRCUITS.json: [{"name": "a", "qubits": 2, "circuit": [{"gate": "h", "target": 0}, {"gate": "cnot", "control": 0, "target": 1}]}, ...]
Results go in JOBS.json beside the circuits. Outcomes are whole numbers with qubit 0 as the lowest bit."""
import argparse, json, os, sys, time, urllib.error, urllib.parse, urllib.request
from concurrent.futures import ThreadPoolExecutor
API, USD = "https://api.ionq.co/v0.4", 5.00      # dollars per credit, seen on the purchase page on 26 December 2026, before any tax
def call(path, body=None):
    h = {"Content-Type": "application/json", "User-Agent": "ionq-quote/1.0"}
    if os.environ.get("IONQ_API_KEY"): h["Authorization"] = "apiKey "+os.environ["IONQ_API_KEY"]
    for wait in (2, 5, 10, None):
        try: return json.load(urllib.request.urlopen(urllib.request.Request(API+path, json.dumps(body).encode() if body else None, h), timeout=60))
        except urllib.error.HTTPError as e:
            msg = e.read().decode()[:400]
            if e.code == 429 and wait: time.sleep(wait); continue      # refused, so safe to send again
            raise SystemExit(f"IonQ said {e.code}: {msg}")
def counts(c): two = sum(1 for g in c["circuit"] if "control" in g or "controls" in g or len(g.get("targets", [])) > 1); return len(c["circuit"])-two, two
def quote(cs, shots, backend, show=True):
    kinds = {}
    for c in cs: k = (c["qubits"],)+counts(c); kinds[k] = kinds.get(k, 0)+1
    def one(k): return call("/jobs/estimate?"+urllib.parse.urlencode({"backend": backend, "qubits": k[0], "shots": shots, "1q_gates": k[1], "2q_gates": k[2]}))
    with ThreadPoolExecutor(4) as p: est = dict(zip(kinds, p.map(one, kinds)))
    if any(e["estimated_unit"] != "credits" for e in est.values()): raise SystemExit("IonQ quoted in another unit. Read the reply before going on: "+json.dumps(next(iter(est.values()))))
    total = sum(est[k]["estimated_total_cost"]*n for k, n in kinds.items()); sec = sum(est[k]["estimated_quantum_compute_time_us"]*n for k, n in kinds.items())/1e6
    if show:
        print(f"QUOTE for {len(cs)} circuit(s), {shots} shot(s) each, on {backend}\n  {total:.2f} credits = about ${total*USD:.2f} before tax ({sec:.0f} s of machine time)")
        print(f"  Gates per circuit: up to {max(k[1] for k in kinds)} one-qubit and {max(k[2] for k in kinds)} two-qubit\n  An estimate from gate counts. A dry run is closer, and the final charge can still differ.")
        print(f"  Predicted wait in the queue: about {max(e['current_predicted_queue_time'] for e in est.values())/6e4:.0f} minutes")
        print("  Credits are sold from 25 ($125) upwards. The API key can't show the balance: see the Spend page at cloud.ionq.com.")
    return total
def body(c, shots, backend, noise=None, dry=False):
    b = {"type": "ionq.circuit.v1", "name": c["name"], "shots": shots, "backend": backend, "input": {"qubits": c["qubits"], "gateset": c.get("gateset", "qis"), "circuit": c["circuit"]}}
    if backend == "simulator": b.update({"noise": {"model": noise}} if noise else {})
    else: b["settings"] = {"error_mitigation": {"debiasing": False}}
    if dry: b["dry_run"] = True
    return b
def save(f, d): open(f+".tmp", "w").write(json.dumps(d, indent=1)); os.replace(f+".tmp", f)
def fetch(f, limit):
    d = json.load(open(f)); end = time.time()+limit
    def look(j):
        if j.get("done"): return
        r = call("/jobs/"+j["id"]); j["status"] = r["status"]
        if r["status"] in ("completed", "failed", "canceled"):
            j["failure"] = r.get("failure"); j["done"] = True
            if d["backend"] != "simulator": j["cost"] = call(f"/jobs/{j['id']}/cost")
            if r["status"] == "completed" and not d["dry"]: j["probabilities"] = call(f"/jobs/{j['id']}/results/probabilities")
    while True:
        with ThreadPoolExecutor(4) as p: list(p.map(look, d["jobs"]))
        save(f, d); left = sum(not j.get("done") for j in d["jobs"])
        if not left or time.time() > end: break
        time.sleep(3)
    st = {}
    for j in d["jobs"]: st[j["status"]] = st.get(j["status"], 0)+1
    print(f"{f}: {st}"+(f". Not finished: run 'fetch {f}' later" if left else ""))
    for j in d["jobs"]:
        if j.get("failure"): print("  failed:", j["name"], j["failure"]); break
    if d["backend"] != "simulator":
        kind = "estimated_cost" if d["dry"] else "cost"; v = [j["cost"][kind]["value"] for j in d["jobs"] if j.get("cost", {}).get(kind)]
        if v: print(f"  {'Dry-run quote' if d['dry'] else 'Charged'} for {len(v)} circuit(s): {sum(v):.2f} credits = about ${sum(v)*USD:.2f} before tax")
    return d
def send(cs, a, backend, dry=False, noise=None, note=None):
    f = a.out or a.file.rsplit(".json", 1)[0]+(".dry" if dry else ".sim" if backend == "simulator" else ".run")+".jobs.json"
    if os.path.exists(f): raise SystemExit(f"{f} already exists. Fetch it, or give another name with --out")
    d = {"backend": backend, "shots": a.shots, "noise": noise, "dry": dry, "note": note, "sent": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()), "jobs": []}
    for c in cs:                                  # save after each one, so a crash can't lose a paid job
        d["jobs"].append({"name": c["name"], "id": call("/jobs", body(c, a.shots, backend, noise, dry))["id"], "status": "sent"}); save(f, d)
    return fetch(f, a.wait)
if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("do", choices=["status", "quote", "sim", "dryrun", "run", "fetch"]); p.add_argument("file", nargs="?"); p.add_argument("--shots", type=int, default=1)
    p.add_argument("--backend", default="qpu.forte-enterprise-1"); p.add_argument("--noise"); p.add_argument("--max-credits", type=float); p.add_argument("--approved")
    p.add_argument("--out"); p.add_argument("--wait", type=int, default=50, help="seconds to wait for results")
    a = p.parse_args()
    if a.do == "status":
        for b in call("/backends"):
            if b["status"] == "retired": continue
            print(f"{b['backend']}: {b['status']}, {b['qubits']} qubits, average queue {b['average_queue_time']/3.6e6:.1f} hours")
            if b.get("characterization_id"):
                c = call(f"/backends/{b['backend']}/characterizations?limit=1")["characterizations"][0]; f = c["fidelity"]
                print(f"   {c['date'][:10]} median errors: two-qubit {1-f['2q']['median']:.2%}, one-qubit {1-f['1q']['median']:.2%}, readout {1-f['spam']['median']:.2%}. Memory time T2 {c['timing']['t2']} s")
        sys.exit()
    if not a.file: p.error("give a file")
    if a.do == "fetch": fetch(a.file, a.wait); sys.exit()
    cs = json.load(open(a.file))
    if a.do == "sim": send(cs, a, "simulator", noise=a.noise); sys.exit()
    if not a.backend.startswith("qpu."): p.error("--backend must be a qpu for this command")
    total = quote(cs, a.shots, a.backend)
    if a.do == "dryrun": send(cs, a, a.backend, dry=True)
    if a.do == "run":
        if a.max_credits is None or not a.approved: raise SystemExit("NOT SENT. Show the user this quote. Once they say yes, add --max-credits and --approved.")
        if total > a.max_credits: raise SystemExit(f"NOT SENT. The quote of {total:.2f} is over the limit of {a.max_credits}.")
        send(cs, a, a.backend, note={"approved": a.approved, "max_credits": a.max_credits, "quote": round(total, 3)})
