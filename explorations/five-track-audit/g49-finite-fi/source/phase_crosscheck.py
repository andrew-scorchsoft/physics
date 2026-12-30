"""Second-prime rerun of coordinator's necessary-rank proof with different affine lines."""
from pathlib import Path
def runscript(filename):
    p=Path(__file__).resolve().parents[1]/filename
    code=p.read_text()
    if filename=='allphases.py':
        code=code.replace("Path(__file__).with_name('rank.py').read_text()", "rank2").replace('314159,314160,314161','271827,271828,271829')
    rank2=(p.with_name('rank.py')).read_text().replace('p=1009','p=2017').replace('314159','271827')
    exec(rank2 if filename=='rank.py' else code,{'rank2':rank2,'__file__':str(p)})
runscript('allphases.py')
runscript('rank.py')
