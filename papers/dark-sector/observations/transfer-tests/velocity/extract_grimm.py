"""Recreate the two numerical data files from the authors' Zenodo source ZIP."""
from pathlib import Path
import ast
import hashlib
import json
import sys
import zipfile
import numpy as np

archive=Path(sys.argv[1])
if hashlib.sha256(archive.read_bytes()).hexdigest()!='2bd9c5a528ef6d06e3f6627fe347570577b3245f6595238e3242270d988f8d0f':
    raise ValueError('Input differs from the released version.')
out=Path(__file__).parent
with zipfile.ZipFile(archive) as z:
    def member(suffix):
        return next(n for n in z.namelist() if n.endswith('/'+suffix))
    notebook=json.loads(z.read(member('Jhat_fhat_current.ipynb')))
    (out/'grimm_figure2.txt').write_bytes(z.read(member('Source_Data_Files/figure2.txt')))
arrays={}
for i in (2,3,4):
    for node in ast.parse(''.join(notebook['cells'][i]['source'])).body:
        if not isinstance(node,ast.Assign):
            continue
        value=node.value
        factor=1.
        if isinstance(value,ast.BinOp) and isinstance(value.op,ast.Mult):
            factor=ast.literal_eval(value.left)
            value=value.right
        if isinstance(value,ast.Call) and isinstance(value.func,ast.Attribute) and value.func.attr=='array':
            arrays[node.targets[0].id]=(factor*np.array(ast.literal_eval(value.args[0]))).tolist()
(out/'grimm_inputs.json').write_text(json.dumps(arrays,indent=2))
