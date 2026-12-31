"""Generic seven-jet laboratory tank with removable cylindrical guards.
Foundation OpenFOAM 12. No installed-system geometry, operating data or validation.
The bath is an independently supplied lateral stream, not a closed-loop model.
Fixed properties and passive tracers; gravity and metal conduction are omitted.
"""
import argparse
import json
import math
import re
import sys
from collections import defaultdict
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'scripts'))
import generate as base

def build(c):
    D,P,H,L=(c[k] for k in ('D','P','H','L'));R=D/2
    guide_inner=1.18*R;guide_outer=1.4*R
    levels=[0.,c['guard_start'],c['guard_end'],H]
    nz=[5,12,10];n=3;radial_counts=[2,1,4]
    assert 0<R<guide_inner<guide_outer<P/math.sqrt(3)
    assert 0<levels[1]<levels[2]<levels[3]
    coords={};edges={};blocks=[];faces=defaultdict(list);cells=0
    def v(x,y,z):return coords.setdefault(tuple(round(k,12) for k in (x,y,z)),len(coords))
    def fmt(seq):return '('+' '.join(map(str,seq))+')'
    def add(bot,top,shape,bottom=None,outer=()):
        nonlocal cells
        ids=bot+top
        blocks.append('hex '+fmt(ids)+' '+fmt(shape)+' simpleGrading (1 1 1)')
        cells+=math.prod(shape)
        specs=[((0,3,2,1),bottom,shape[:2]),((4,5,6,7),None,shape[:2]),
               ((0,1,5,4),'outer' if 0 in outer else None,(shape[0],shape[2])),
               ((1,2,6,5),'outer' if 1 in outer else None,(shape[1],shape[2])),
               ((2,3,7,6),'outer' if 2 in outer else None,(shape[0],shape[2])),
               ((3,0,4,7),'outer' if 3 in outer else None,(shape[1],shape[2]))]
        for ind,tag,sz in specs:
            f=[ids[i] for i in ind];faces[tuple(sorted(f))].append((f,tag,sorted(sz)))
    axial=[(0,0),(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
    centres=[(P*(i+j/2),P*math.sqrt(3)*j/2) for i,j in axial]
    def tile(x,y,jet):
        def point(rad,i,z):
            th=(i+.5)*math.pi/3
            return x+rad*math.cos(th),y+rad*math.sin(th),z
        def ring(rad,z,curved=False):
            vs=[v(*point(rad,i,z)) for i in range(6)]
            if curved:
                for i in range(6):edges[(vs[i],vs[(i+1)%6])]=fmt(point(rad,i+.5,z))
            return vs*2
        def core(z,r,curve=False):
            q=ring(r,z,curve);return [[v(x,y,z),q[i],q[i+1],q[i+2]] for i in (0,2,4)]
        def ann(z,r1,r2,c1,c2):
            q=ring(r1,z,c1);t=ring(r2,z,c2)
            return [[q[i],t[i],t[i+1],q[i+1]] for i in range(6)]
        def layer(q1,q2,shape,bottom=None,outer=()):
            for lo,hi in zip(q1,q2):add(lo,hi,shape,bottom,outer)
        if jet is None:
            for k,(z0,z1) in enumerate(zip(levels,levels[1:])):
                layer(core(z0,P/math.sqrt(3)),core(z1,P/math.sqrt(3)),(n,n,nz[k]),
                      'base' if k==0 else None,(1,2))
            return
        inlet='jet'+str(jet)
        layer(core(-L,.55*R),core(0,.55*R),(n,n,8),inlet)
        layer(ann(-L,.55*R,R,False,True),ann(0,.55*R,R,False,True),(n,n,8),inlet)
        radii=[R,guide_inner,guide_outer,P/math.sqrt(3)]
        for k,(z0,z1) in enumerate(zip(levels,levels[1:])):
            layer(core(z0,.55*R),core(z1,.55*R),(n,n,nz[k]))
            layer(ann(z0,.55*R,R,False,True),ann(z1,.55*R,R,False,True),(n,n,nz[k]))
            for j,(a,b) in enumerate(zip(radii,radii[1:])):
                if c['guarded'] and k==1 and j==1:continue
                outer=(1,) if j==2 else ()
                layer(ann(z0,a,b,True,j!=2),ann(z1,a,b,True,j!=2),
                      (radial_counts[j],n,nz[k]),'base' if k==0 else None,outer)
    for i in range(-2,3):
        for j in range(-2,3):
            if max(abs(i),abs(j),abs(i+j))<=2:
                tile(P*(i+j/2),P*math.sqrt(3)*j/2,axial.index((i,j)) if (i,j) in axial else None)
    xyz=list(coords);patches=defaultdict(list);areas=defaultdict(float)
    for key,entries in faces.items():
        ids,name,sz=entries[0]
        if len(entries)==2:
            assert sz==entries[1][2],(sz,entries[1])
            assert name in (None,'outer') and entries[1][1] in (None,'outer')
            continue
        assert len(entries)==1
        if name=='outer':
            p=[xyz[i] for i in ids]
            # Select opposite lateral faces of the middle height band.
            a=[p[1][k]-p[0][k] for k in range(3)]
            b=[p[2][k]-p[0][k] for k in range(3)]
            normal=(a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
            length=math.sqrt(sum(q*q for q in normal))
            if abs(min(q[2] for q in p)-levels[1])<1e-9 and abs(max(q[2] for q in p)-levels[2])<1e-9 and abs(normal[0])>.8*length:
                name='bathIn' if normal[0]<0 else 'bathOut'
                areas[name]+=abs(normal[0])
            else:name='wall'
        elif name is None:name='wall'
        patches[name].append(fmt(ids))
    assert all(len(patches['jet'+str(i)])==9 for i in range(7))
    assert areas['bathIn']>0 and abs(areas['bathIn']-areas['bathOut'])<1e-10
    c['bath_in_x_projected_area_m2']=areas['bathIn']
    c['bath_out_x_projected_area_m2']=areas['bathOut']
    c['mesh_patch_block_faces']={key:len(vv) for key,vv in patches.items()}
    body='scale 1;\nvertices\n(\n'+'\n'.join(map(fmt,xyz))+'\n);\nblocks\n(\n'+'\n'.join(blocks)+'\n);\nedges\n(\n'
    body+='\n'.join(f'arc {i} {j} {mid}' for (i,j),mid in edges.items())+'\n);\nboundary\n(\n'
    for name,parts in sorted(patches.items()):
        kind='wall' if name in ('base','wall') else 'patch'
        body+=name+'\n{ type '+kind+'; faces (\n'+'\n'.join(parts)+'\n); }\n'
    return body+');\nmergePatchPairs ();\n',centres,cells

def prepare(out,guarded,bath_speed,iterations):
    # Laboratory parameters, deliberately independent of reactor records.
    c=dict(description='Illustrative constant-property liquid-metal tank with independent lateral feed',
           classification='illustrative laboratory geometry',P=.060,D=.030,H=.180,L=.060,
           guard_start=.030,guard_end=.105,z_probe=.067,guarded=guarded,
           U=[.20]+[.40]*6,bath_speed_m_s=bath_speed,
           nu=3.0e-7,alpha=6.6e-5,Prt=1.,closure='constantPrt',intensity=.05,
           length_over_D=.07,iterations=iterations,scheme='upwind',thermal_scheme='upwind',
           sweep_m_s=None,probe_offsets=[[0,0]],rings=2,n=3,radial=4,axial=27,upstream=8,
           limitations=['steady forced convection','passive tracers','no buoyancy','no thermowell solid','no thermal validation'])
    base.build=build
    base.generate(c,out)
    def fixed(v):return 'type fixedValue; value uniform '+str(v)+';'
    Z='type zeroGradient;'
    kb=1.5*(bath_speed*c['intensity'])**2
    wb=math.sqrt(kb)/(.09**.25*c['length_over_D']*c['D'])
    for p in (out/'0').iterdir():
        s=p.read_text(); name=p.name
        side=re.search(r'(?m)^sides \{ ([^}]+)\}',s); top=re.search(r'(?m)^top \{ ([^}]+)\}',s)
        assert side and top
        old=side.group(1)
        if name=='U': bi=fixed(f'({bath_speed} 0 0)');bo=old
        elif name=='p': bi=Z;bo=fixed(0)
        elif name=='k':bi=fixed(kb);bo=old
        elif name=='omega':bi=fixed(wb);bo=old
        elif name=='nut': bi=bo=old
        elif name.startswith('tag'):
            j=int(name[3:]);v=([int(i==j) for i in range(8)] if j<8 else [.13,.81,.28,.72,.33,.56,.46,.23])[7]
            bi=fixed(v);bo=old
        else:raise ValueError(name)
        s=s[:side.start()]+f'bathIn {{ {bi} }}'+s[side.end():]
        s=re.sub(r'(?m)^top \{ [^}]+\}',f'bathOut {{ {bo} }}',s)
        p.write_text(s)
    # Pipe and guard surfaces are part of the wall patch, with adiabatic tracer BC.
    # Record laboratory configuration and geometry for validation.
    path=out/'manifest.json'
    m=json.loads(path.read_text());m['inputs']=c;path.write_text(json.dumps(m,indent=2))
    print(json.dumps({'guarded':guarded,'cells':m['cells'],'patches':c['mesh_patch_block_faces'],'bath_areas':c['bath_in_x_projected_area_m2']},indent=2))

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--case',required=True,type=Path)
    ap.add_argument('--guard',choices=['open','guided'],required=True);ap.add_argument('--bath-speed',type=float,default=.05)
    ap.add_argument('--iterations',type=int,default=1200);a=ap.parse_args()
    assert a.bath_speed>0
    prepare(a.case,a.guard=='guided',a.bath_speed,a.iterations)
