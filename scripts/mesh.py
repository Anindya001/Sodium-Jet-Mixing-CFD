"""Conformal hexagonal tiles with circular bores, all distances in metres."""
from math import cos,sin,pi,sqrt,dist
from collections import defaultdict

def build(c):
    D,P,H,L=(c[k] for k in ('D','P','H','L'))
    R=D/2
    n,m,a,b,rings=(c[k] for k in ('n','radial','axial','upstream','rings'))
    if not (0<D<P and 0<c['z_probe']<H and L>0 and rings>=1 and
            all(type(v)==int and v>0 for v in (n,m,a,b,rings))):
        raise ValueError('Check geometry, probe elevation and mesh counts')
    verts={}; edges={}; blocks=[]; faces=defaultdict(list); count=0
    def vertex(x,y,z):
        q=tuple(round(v,12) for v in (x,y,z))
        return verts.setdefault(q,len(verts))
    def fmt(seq):return '('+' '.join(map(str,seq))+')'
    def block(bot,top,shape,bottom=None,wall=False):
        nonlocal count
        cell=bot+top
        blocks.append('hex '+fmt(cell)+' '+fmt(shape)+' simpleGrading (1 1 1)')
        count+=shape[0]*shape[1]*shape[2]
        for ij,patch,sz in [((0,3,2,1),bottom,shape[:2]),((4,5,6,7),'top' if bottom is None or bottom=='base' else None,shape[:2]),
          ((0,1,5,4),None,(shape[0],shape[2])),((1,2,6,5),'wall' if wall else None,(shape[1],shape[2])),
          ((2,3,7,6),None,(shape[0],shape[2])),((3,0,4,7),None,(shape[1],shape[2]))]:
            ids=[cell[i] for i in ij]
            faces[tuple(sorted(ids))].append((ids,patch,sorted(sz)))
    # Each circular cross-section is three quads. Outer annuli link to six flat sides.
    def tile(x,y,jet):
        def pt(rad,i,z):
            t=(i+.5)*pi/3
            return (x+rad*cos(t),y+rad*sin(t),z)
        def ring(rad,z,curved=False):
            ids=[vertex(*pt(rad,i,z)) for i in range(6)]
            if curved:
                for i in range(6):
                    key=(ids[i],ids[(i+1)%6])
                    edges[key]=fmt(pt(rad,i+.5,z))
            return ids*2
        def core(z,rad):
            q=ring(rad,z)
            return [[vertex(x,y,z),q[i],q[i+1],q[i+2]] for i in range(0,6,2)]
        # Solid buffer tiles use a plain hexagonal extrusion.
        for bot,top in zip(core(0,.55*R if jet is not None else P/sqrt(3)),core(H,.55*R if jet is not None else P/sqrt(3))):
            block(bot,top,(n,n,a),'base' if jet is None else None)
        if jet is None:return
        for bot,top in zip(core(-L,.55*R),core(0,.55*R)):
            block(bot,top,(n,n,b),'jet'+str(jet))
        def bore(z):
            q=ring(.55*R,z);t=ring(R,z,True)
            return [[q[i],t[i],t[i+1],q[i+1]] for i in range(6)]
        for bot,top in zip(bore(-L),bore(0)):
            block(bot,top,(n,n,b),'jet'+str(jet),True)
        for bot,top in zip(bore(0),bore(H)):
            block(bot,top,(n,n,a))
        def annuli(z):
            q=ring(R,z,True);t=ring(P/sqrt(3),z)
            return [[q[i],t[i],t[i+1],q[i+1]] for i in range(6)]
        for bot,top in zip(annuli(0),annuli(H)):
            block(bot,top,(m,n,a),'base')
    jetids=[(0,0),(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
    centres=[]
    for i,j in jetids:
        centres.append((P*(i+j/2),P*sqrt(3)*j/2))
    for i in range(-rings,rings+1):
        for j in range(-rings,rings+1):
            if max(abs(i),abs(j),abs(i+j))<=rings:
                tile(P*(i+j/2),P*sqrt(3)*j/2,jetids.index((i,j)) if (i,j) in jetids else None)
    xyz=list(verts);patches=defaultdict(list)
    for key,entries in faces.items():
        ids,name,sz=entries[0]
        if len(entries)==2:
            assert sz==entries[1][2] and name is None and entries[1][1] is None
            continue
        assert len(entries)==1
        if name is None:
            if min(xyz[k][2] for k in key)<0:name='wall'
            else:
                assert min(dist(xyz[k][:2],(0,0)) for k in key)>(rings-.7)*P
                name='sides'
        patches[name].append(fmt(ids))
    assert len(patches['wall'])==42 and all(len(patches['jet'+str(i)])==9 for i in range(7))
    body='scale 1;\nvertices\n(\n'+'\n'.join(map(fmt,xyz))+'\n);\nblocks\n(\n'+'\n'.join(blocks)+'\n);\nedges\n(\n'
    body+='\n'.join(f'arc {i} {j} {mid}' for (i,j),mid in edges.items())+'\n);\nboundary\n(\n'
    for name,parts in sorted(patches.items()):
        kind='wall' if name in ('base','wall') else 'patch'
        body+=name+'\n{ type '+kind+'; faces (\n'+'\n'.join(parts)+'\n); }\n'
    return body+');\nmergePatchPairs ();\n',centres,count
