"""Separate numerical consistency checks from evidence of steady convergence."""
from pathlib import Path
import sys,json,csv,math,re

def check(case,out):
    m=json.loads((case/'manifest.json').read_text())
    log=(out/'solve.log').read_text()
    rows=[]
    for j in range(9):
        f=next((case/'postProcessing'/'sensors').glob('*/tag'+str(j)))
        data=[[float(v) for v in l.split()] for l in f.read_text().splitlines() if l.strip() and not l.lstrip().startswith('#')]
        assert data and all(len(row)==len(m['probes'])+1 for row in data)
        assert all(math.isfinite(x) and abs(x)<1e6 for row in data for x in row)
        assert data[-1][0]==m['inputs']['iterations']
        rows.append(data)
    assert all([r[0] for r in t]==[r[0] for r in rows[0]] for t in rows)
    last=list(zip(*(r[-1][1:] for r in rows)))
    err=max(abs(sum(row[:8])-1) for row in last)
    hold=max(abs(sum(q*w for q,w in zip(row,m['weights']))-row[8]) for row in last)
    drift=max(abs(y-x) for tag in rows for r in tag[-20:] for x,y in zip(r[1:],tag[-1][1:]))
    residuals={}
    model=m['inputs']['turbulence_model']
    turb=[] if model=='laminar' else ['k','epsilon' if model=='RNGkEpsilon' else 'omega']
    for field in ['Ux','Uy','Uz','p']+turb+['tag'+str(n) for n in range(9)]:
        res=re.findall(r'Solving for '+field+r', Initial residual = ([^,]+),',log)
        if not res:raise RuntimeError('No residual trace for '+field)
        residuals[field]=float(res[-1])
    phi=(case/str(m['inputs']['iterations'])/'phi').read_text()
    q=[]
    for patch in [f'jet{i}' for i in range(7)]+['top','sides']:
        block=re.search(r'\b'+patch+r'\s*\{([^}]+)\}',phi).group(1)
        vals=re.search(r'value\s+nonuniform\s+List<scalar>\s+(\d+)\s*\(([^)]*)\)',block)
        if vals:
            flux=list(map(float,vals.group(2).split()))
            assert len(flux)==int(vals.group(1))
        else:
            val=float(re.search(r'value\s+uniform\s+([^;]+);',block).group(1))
            mesh=(case/'constant/polyMesh/boundary').read_text()
            count=int(re.search(r'\b'+patch+r'\s*\{[^}]*?nFaces\s+(\d+)',mesh).group(1))
            flux=[val]*count
        q.append(sum(flux))
    stationary=model=='laminar'
    if stationary:
        assert max(map(abs,q))<1e-10, 'Stationary reference has nonzero boundary flow'
        imbalance=None
    else:
        imbalance=abs(sum(q))/abs(sum(q[:7]))
        assert all(v<0 for v in q[:7])
    summary={'type':'illustrative laboratory CFD','inputs':m['inputs'],
        'source_flux_m3_s':q[:7], 'stationary_reference':stationary,'max_probe_closure_error':err,
        'cells':m['cells'],'closure':m['inputs']['closure'],'relative_flux_imbalance':imbalance,
        'central_probe_tags':last[0][:8],'probe_rows':[list(row[:8]) for row in last],
        'central_neighbour_sum':sum(last[0][1:7]),
        'central_total_external':sum(last[0][1:8]),
        'probe_contributions':[{'probe_index':i,'self':r[i%7],
            'neighbours':sum(r[j] for j in range(7) if j!=i%7),
            'ambient':r[7],'total_external':sum(r[j] for j in range(8) if j!=i%7)}
            for i,r in enumerate(last)],'max_probe_holdout_error':hold,
        'last20_probe_drift':drift,'final_initial_residuals':residuals,
        'min_tag':min(map(min,last)),'max_tag':max(map(max,last)),
        'steady_screen':len(rows[0])>=20 and drift<1e-4 and max(residuals.values())<1e-4}
    print(json.dumps({k:v for k,v in summary.items() if k!='probe_rows'},indent=2))
    (out/'summary.json').write_text(json.dumps(summary,indent=2))
    with (out/'synthetic_probes.csv').open('w') as h:
        w=csv.writer(h);w.writerow(['x','y','z']+['jet'+str(i) for i in range(7)]+['background','holdout'])
        for p,r in zip(m['probes'],last):w.writerow([*p,*r])
    if (imbalance is not None and imbalance>1e-4) or err>1e-3 or hold>1e-3 or summary['min_tag']<-.01 or summary['max_tag']>1.01:
        raise RuntimeError('Study consistency check failed')
    if not summary['steady_screen']:print('::warning::Fixed iteration test only. Steady screen NOT passed.')
    # Recovered actual sampled plane values, without interpolation beyond the
    # OpenFOAM cell-point sampling itself.  Write all 8 tag fields and vector U.
    for name,locations in m.get('planes',{}).items():
        plane=case/'postProcessing'/name
        profiles=[]
        for j in range(8):
            f=next(plane.glob('*/tag'+str(j)))
            line=[l for l in f.read_text().splitlines() if l.strip() and not l.lstrip().startswith('#')][-1]
            data=list(map(float,line.split()))
            assert data[0]==m['inputs']['iterations'] and len(data)==len(locations)+1
            profiles.append(data[1:])
        f=next(plane.glob('*/U'))
        line=[l for l in f.read_text().splitlines() if l.strip() and not l.lstrip().startswith('#')][-1]
        time=float(line.split()[0])
        vectors=[tuple(map(float,v.split())) for v in re.findall(r'\(([^()]+)\)',line)]
        assert time==m['inputs']['iterations'] and len(vectors)==len(locations)
        with (out/(name+'.csv')).open('w') as h:
            w=csv.writer(h);w.writerow(['x','y','z','Ux','Uy','Uz']+['tag'+str(i) for i in range(8)])
            for p,u,r in zip(locations,vectors,zip(*profiles)):
                assert all(math.isfinite(x) and abs(x)<1e6 for x in (*u,*r))
                w.writerow([*p,*u,*r])
if __name__=='__main__':check(Path(sys.argv[1]),Path(sys.argv[2]))
