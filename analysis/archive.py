"""Collect unmodified summary.json files from locally unpacked Actions artifacts."""
from pathlib import Path
import sys,json
from compare import names
def collect(root,required=True):
    data={}
    for k in names:
        prefix='guided-' if k in ['open','sleeve','well'] else 'seven-jet-'
        p=root/(prefix+k)/'diagnostics/summary.json'
        if not p.exists():p=root/(k+'.json')
        if not p.exists() and not required:continue
        d=json.loads(p.read_text())
        if d['type']!='synthetic CI test only' or len(d['probe_rows'])!=7:raise ValueError(p)
        data[k]=d
    return data
if __name__=='__main__':
    print(json.dumps(collect(Path(sys.argv[1]),'--partial' not in sys.argv),indent=2))
