"""Generate a coarse rasterised circular-inlet blockMesh check case.
This is a geometry smoke test, not a physical CFD model.
"""
import argparse,json,math
from pathlib import Path
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--config',default='config/geometry.json')
    p.add_argument('--case',default='case')
    a=p.parse_args(); c=json.loads(Path(a.config).read_text()); sys=Path(a.case)/'system'; sys.mkdir(parents=True,exist_ok=True)
    D,P,W,H=[float(c[k]) for k in ('diameter_m','pitch_m','width_m','height_m')]
    nx,ny,nz=[int(c[k]) for k in ('nx','ny','nz')]
    if not (min(D,P,W,H)>0 and P>D and P+D/2<W/2 and 0<c['tc_height_m']<H and min(nx,ny,nz)>0):raise ValueError('invalid geometry')
    centers=[(0,0)]+[(P*math.cos(i*math.pi/3),P*math.sin(i*math.pi/3)) for i in range(6)]
    x=[W*(i/nx-.5) for i in range(nx+1)];y=[W*(j/ny-.5) for j in range(ny+1)]
    def v(i,j,k):return k*(nx+1)*(ny+1)+j*(nx+1)+i
    verts=[f'({xx:.12g} {yy:.12g} {zz:.12g})' for zz in [0,H] for yy in y for xx in x]
    blocks=[];patch={f'jet{i}':[] for i in range(7)};patch.update(base=[],top=[],sides=[])
    def face(name,ids):patch[name].append('('+' '.join(map(str,ids))+')')
    for j in range(ny):
        for i in range(nx):
            b=[v(i,j,0),v(i+1,j,0),v(i+1,j+1,0),v(i,j+1,0),v(i,j,1),v(i+1,j,1),v(i+1,j+1,1),v(i,j+1,1)]
            blocks.append('hex ('+' '.join(map(str,b))+f') (1 1 {nz}) simpleGrading (1 1 1)')
            xx=(x[i]+x[i+1])/2;yy=(y[j]+y[j+1])/2
            ids=[k for k,(cx,cy) in enumerate(centers) if (xx-cx)**2+(yy-cy)**2<=D**2/4]
            assert len(ids)<=1
            face(f'jet{ids[0]}' if ids else 'base',[b[k] for k in (0,3,2,1)])
            face('top',[b[k] for k in (4,5,6,7)])
            if i==0:face('sides',[b[k] for k in (0,4,7,3)])
            if i==nx-1:face('sides',[b[k] for k in (1,2,6,5)])
            if j==0:face('sides',[b[k] for k in (0,1,5,4)])
            if j==ny-1:face('sides',[b[k] for k in (3,7,6,2)])
    assert all(patch[f'jet{i}'] for i in range(7)), 'jet has no inlet faces'
    assert sum(len(patch[k]) for k in ['base']+[f'jet{i}' for i in range(7)])==nx*ny
    def header(obj):return 'FoamFile\n{\n version 2.0;\n format ascii;\n class dictionary;\n object '+obj+';\n}\n'
    boundary=[]
    for k,faces in patch.items():
        boundary.append(f'{k}\n{{\n type '+('wall' if k=='base' else 'patch')+';\n faces\n(\n'+'\n'.join(faces)+'\n);\n}')
    (sys/'blockMeshDict').write_text(header('blockMeshDict')+'convertToMeters 1;\nvertices\n(\n'+'\n'.join(verts)+'\n);\nblocks\n(\n'+'\n'.join(blocks)+'\n);\nedges ();\nboundary\n(\n'+'\n'.join(boundary)+'\n);\nmergePatchPairs ();\n')
    (sys/'controlDict').write_text(header('controlDict')+'application foamRun;\nstartFrom startTime;\nstartTime 0;\nstopAt endTime;\nendTime 1;\ndeltaT 1;\nwriteControl timeStep;\nwriteInterval 1;\n')
    metrics={'cells':nx*ny*nz,'inlet_faces':[len(patch[f'jet{i}']) for i in range(7)],'purpose':'synthetic mesh only'}
    (Path(a.case)/'mesh_manifest.json').write_text(json.dumps(metrics,indent=2))
    print(metrics)
if __name__=='__main__':main()
