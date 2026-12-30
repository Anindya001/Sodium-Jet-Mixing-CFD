from generate import generate
from pathlib import Path
import json,tempfile,math
c=json.loads(Path('config/synthetic.json').read_text())
with tempfile.TemporaryDirectory() as d:
    for n in (3,4,6):
        cc=dict(c,n=n,radial=round(n*4/3),axial=8*n,upstream=round(8*n/3))
        p=Path(d)/str(n)
        generate(cc,p)
        m=json.loads((p/'manifest.json').read_text())
        assert len(m['probes'])==7
        assert all(abs(math.hypot(*q)-cc['P'])<1e-10 for q in m['centres'][1:])
        assert (p/'system/blockMeshDict').read_text().count('arc ')==126
        for j in range(9):assert (p/'0'/f'tag{j}').exists()
    for i,over in enumerate([{'P':c['D']},{'z_probe':c['H']},{'U':[1]},{'alpha':0},{'closure':'unknown'}]):
        try:generate(dict(c,**over),Path(d)/f'invalid{i}')
        except ValueError:pass
        else:raise RuntimeError('Invalid config was accepted')
