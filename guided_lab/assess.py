"""Audit the illustrative liquid-metal tank without accepting unsteadiness."""
import csv,json,math,re,sys
from pathlib import Path
case,output=map(Path,sys.argv[1:])
meta=json.loads((case/'manifest.json').read_text())
log=(output/'solve.log').read_text()
def samples(j):
    file=next((case/'postProcessing'/'sensors').glob(f'*/tag{j}'))
    a=[list(map(float,line.split())) for line in file.read_text().splitlines() if line.strip() and not line.lstrip().startswith('#')]
    if not a or len(a[-1])!=len(meta['probes'])+1 or a[-1][0]!=meta['inputs']['iterations']:raise RuntimeError('Incomplete probe time history')
    assert all(len(r)==len(meta['probes'])+1 and all(math.isfinite(v) for v in r) for r in a)
    return a
rows=[samples(j) for j in range(9)]
assert all([r[0] for r in a]==[r[0] for r in rows[0]] for a in rows)
last=list(zip(*(a[-1][1:] for a in rows)))
closure=max(abs(sum(r[:8])-1) for r in last)
holdout=max(abs(sum(t*w for t,w in zip(r,meta['weights']))-r[8]) for r in last)
drift=max(abs(x-y) for a in rows for r in a[-20:] for x,y in zip(r[1:],a[-1][1:]))
res={}
for field in ['Ux','Uy','Uz','p','k','omega']+[f'tag{i}' for i in range(9)]:
    vals=re.findall(r'Solving for '+field+r', Initial residual = ([^,]+),',log)
    if not vals:raise RuntimeError('Missing residual for '+field)
    res[field]=float(vals[-1])
phi=(case/str(meta['inputs']['iterations'])/'phi').read_text()
boundary=(case/'constant/polyMesh/boundary').read_text()
q={}
for patch in list(meta['inputs']['mesh_patch_block_faces']):
    b=re.search(r'\b'+patch+r'\s*\{([^}]+)\}',phi).group(1)
    m=re.search(r'value\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(([^)]*)\)',b)
    if m:
        v=list(map(float,m.group(2).split()));assert len(v)==int(m.group(1));q[patch]=sum(v)
    else:
        v=float(re.search(r'value\s+uniform\s+([^;]+);',b).group(1))
        n=int(re.search(r'\b'+patch+r'\s*\{[^}]*?nFaces\s+(\d+)',boundary).group(1))
        q[patch]=n*v
qin=sum(-v for v in q.values() if v<0)
assert qin>0
imbalance=abs(sum(q.values()))/qin
lo,hi=min(min(r[:8]) for r in last),max(max(r[:8]) for r in last)
checks={'residual':max(res.values())<1e-4,'drift':drift<1e-4 and len(rows[0])>=20,
        'continuity':imbalance<=1e-4,'tracer_closure':closure<=1e-3,'holdout':holdout<=1e-3,
        'bounds':lo>=-1e-6 and hi<=1+1e-6}
s=dict(classification='illustrative laboratory CFD',inputs=meta['inputs'],cells=meta['cells'],
       boundary_flux_m3_s=q,relative_flux_imbalance=imbalance,closure_error=closure,holdout_error=holdout,
       last20_probe_drift=drift,final_residuals=res,min_probe_tag=lo,max_probe_tag=hi,checks=checks,
       preliminary_screen=all(checks.values()),probe_rows=last)
(output/'summary.json').write_text(json.dumps(s,indent=2))
with (output/'probe_sources.csv').open('w') as f:
    w=csv.writer(f);w.writerow(['x','y','z']+[f'jet{i}' for i in range(7)]+['bath','holdout'])
    for p,r in zip(meta['probes'],last):w.writerow([*p,*r])
print(json.dumps(s,indent=2));sys.exit(0 if s['preliminary_screen'] else 1)
