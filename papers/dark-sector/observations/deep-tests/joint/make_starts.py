"""Create a small explicit list of parameter starts for native refitting."""
import argparse
import json
from pathlib import Path

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output',type=Path)
    parser.add_argument('map',nargs='+',help='target_model=source_result.json')
    args=parser.parse_args()
    out=[]
    for item in args.map:
        model,source=item.split('=',1)
        p=json.loads(Path(source).read_text())
        out.append(dict(scope='full',model=model,parameters=p['parameters']))
    args.output.write_text(json.dumps(out,indent=2)+'\n')
