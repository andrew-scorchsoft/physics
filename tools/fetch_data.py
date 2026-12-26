"""Download the outside data that isn't stored in this repo. Usage: python tools/fetch_data.py [name ...]

These files have no clear licence for sharing copies, so we link to them instead.
Each one is checked against the SHA-256 of the file we used. Existing files are left alone.
"wenzl" also needs PyMuPDF 1.26.7, because later versions number the lines in the figure differently.
"""
import csv, hashlib, io, shutil, subprocess, sys, tempfile
from pathlib import Path
from urllib.request import Request, urlopen

OBS = Path(__file__).resolve().parents[1] / "papers/dark-sector/observations"
SHA = {
    "first-tests/data/bk18/BK18_r_likelihood_20210607.txt":
        "b3320d2d5b739cbf04d23c2dc2f5275e706b861cc3a5eafa7e626121d0657889",
    "survey/distortions/monopole.txt":
        "df793c3dca09ebfa7dbc5aa0ec1951daa8884431bc30eff28a710d7516cf50fa",
    "further-tests/geometry-independent/data/HzTable_MM_BC03.dat":
        "32ce92caf251cb60a7a837c71f1856bea2b44fa5c1041f85410d11cb8164da98",
    "further-tests/geometry-independent/data/data_MM20.dat":
        "577ac2f346e346fe7cf94daa7b7000c05d04ebc8a029cda31e0d8643b956a485",
    "survey/timing/j1909_timing.csv":
        "31e38066cff57b4fcefb1ec7549227efc97e0379be5ffe2730ea55c3a1effc07",
    "other-probes/acoustic/bandpowers.csv":
        "5ddb67cb5a08373d8e9b09968da32123c6de8df41a75b67970af8d79a9d69bc9",
    "other-probes/streams/ramos_counts_by_degree.csv":
        "47d87725c9836400a68bc9fefce0365d1608a99a14f06bb958ca8032ea3f8faf",
    "survey/dynamics/wenzl_cmass.csv":
        "1f3f079163ccaa086ed7bf58034835dcfe823b8ebc96bce0a0624de3d2491bc6",
    "survey/dynamics/wenzl_lowz.csv":
        "58132b0c1a7b481fd06d63469123e9af3551d8ea7efb1910117d3e4b01bb407c",
    "further-tests/halo/wenzl_cmass.csv":
        "1f3f079163ccaa086ed7bf58034835dcfe823b8ebc96bce0a0624de3d2491bc6",
    "further-tests/halo/wenzl_lowz.csv":
        "58132b0c1a7b481fd06d63469123e9af3551d8ea7efb1910117d3e4b01bb407c",
    "further-tests/response/chou_matrix_entries.csv":
        "d4a39d524e1ebe20fa5843d4b5bc77aa2fc503b485507885342fa0b84a6313ba",
}
GITLAB = "https://gitlab.com/mmoresco/CCcovariance/-/raw/881413330a7f1e1e5203607d6964db49b4c6c461/data/"
INPTA = "https://raw.githubusercontent.com/inpta/InPTA.DR2/e2806fcb2c238ec38dd80784dfcb1e6c82f54728/"

def get(url):
    with urlopen(Request(url, headers={"User-Agent": "Mozilla/5.0 (research data fetch)"}), timeout=90) as r: return r.read()

def direct(path, url): return lambda: (OBS / path).write_bytes(get(url))

def run(folder, script, *args):
    subprocess.run([sys.executable, script, *map(str, args)], cwd=OBS / folder, check=True, stdout=subprocess.DEVNULL)

def inpta():
    out = io.StringIO(); w = csv.writer(out, lineterminator="\n")
    w.writerow(("topocentric_mjd", "toa_error_us", "integration_s"))
    for line in (OBS / "survey/timing/j1909_manifest.txt").read_text().splitlines():
        for rec in get(INPTA + line.split()[0]).decode().splitlines():
            c = rec.split()
            if c and c[0].startswith("J1909-3744_"): w.writerow((c[2], c[3], c[c.index("-tobs") + 1]))
    (OBS / "survey/timing/j1909_timing.csv").write_text(out.getvalue())

def acoustic():
    with tempfile.TemporaryDirectory() as t:
        run("other-probes/acoustic", "check_spacing.py", "--output", t)
        shutil.copy(Path(t) / "bandpowers.csv", OBS / "other-probes/acoustic/bandpowers.csv")

def wenzl():
    with tempfile.TemporaryDirectory() as t:
        pdf = Path(t) / "wenzl.pdf"; pdf.write_bytes(get("https://arxiv.org/pdf/2405.12795v2"))
        run("survey/dynamics", "extract_wenzl.py", pdf)
    for n in ("cmass", "lowz"): shutil.copy(OBS / f"survey/dynamics/wenzl_{n}.csv", OBS / f"further-tests/halo/wenzl_{n}.csv")

def chou():
    with tempfile.TemporaryDirectory() as t:
        x = Path(t) / "chou.xlsx"
        x.write_bytes(get("https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-56454-0/MediaObjects/41467_2025_56454_MOESM3_ESM.xlsx"))
        run("further-tests/response", "check_response.py", "--extract-xlsx", x)

F = list(SHA)
JOBS = {
    "bicep": (F[0:1], direct(F[0], "https://lambda.gsfc.nasa.gov/data/suborbital/BICEPK_2021/BK18_r_likelihood_20210607.txt")),
    "firas": (F[1:2], direct(F[1], "https://lambda.gsfc.nasa.gov/data/cobe/firas/monopole_spec/firas_monopole_spec_v1.txt")),
    "chronometers": (F[2:4], lambda: [direct(f, GITLAB + f.split("/")[-1])() for f in F[2:4]]),
    "inpta": (F[4:5], inpta),
    "acoustic": (F[5:6], acoustic),
    "sagittarius": (F[6:7], lambda: run("other-probes/streams", "sgr_counts.py", "--refresh")),
    "wenzl": (F[7:11], wenzl),
    "chou": (F[11:12], chou),
}

if __name__ == "__main__":
    names = sys.argv[1:] or list(JOBS)
    if set(names) - set(JOBS): sys.exit("choose from: " + ", ".join(JOBS))
    failed = False
    for name in names:
        paths, job = JOBS[name]
        try:
            if not all((OBS / p).exists() for p in paths):
                for p in paths: (OBS / p).parent.mkdir(parents=True, exist_ok=True)
                job()
            wrong = [p for p in paths if hashlib.sha256((OBS / p).read_bytes()).hexdigest() != SHA[p]]
            print(f"{name}: " + ("ok" if not wrong else "DIFFERENT from the file we used: " + ", ".join(wrong)))
            failed |= bool(wrong)
        except Exception as e:
            print(f"{name}: FAILED, {type(e).__name__}: {str(e)[:200]}"); failed = True
    sys.exit(failed)
