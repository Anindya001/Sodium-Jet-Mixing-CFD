"""Matched grids for studying the effect of idealised stationary sleeves and wells.

The six-fold cross section is extruded in layers. A solid removes fluid
blocks only where it is present. All exposed solid faces are adiabatic walls.
"""
from collections import defaultdict
from math import sin, cos, pi, sqrt, hypot

def build(c):
    D,P,H,L=(c[k] for k in ('D','P','H','L'))
    R=D/2
    g=c['guide']
    ri,ro,rw=[g[k]/2 for k in ('sleeve_id','sleeve_od','well_od')]
    zlo,zhi,ztip=(g[k] for k in ('sleeve_bottom','sleeve_top','well_tip'))
    n=c['n']; rings=c['rings']
    if not (0<rw<R<ri<ro<P/2 and 0<zlo<ztip<zhi<H and 0<c['z_probe']<ztip and L>0):
        raise ValueError('Incompatible geometry or probe in the well')
    if not all(type(v)==int and v>0 for v in [n,rings,c['upstream'],c['axial']]):
        raise ValueError('Invalid grid size')
    levels=[-L,0,zlo,ztip,zhi,H]
    # Matched radial zones. The inner core has three quadrilaterals.
    radii=[.55*rw,rw,R,ri,ro,P/sqrt(3)]
    counts=[max(1,round(n*(b-a)/R*1.8)) for a,b in zip(radii,radii[1:])]
    vertices={}; arcs={}; blocks=[]; faces=defaultdict(list); cells=0
    def fmt(t):return '('+' '.join(map(str,t))+')'
    def vertex(p):
        t=tuple(round(v,12) for v in p)
        return vertices.setdefault(t,len(vertices))
    def block(bot,top,dims,bottom,upper):
        nonlocal cells
        ids=bot+top
        blocks.append('hex '+fmt(ids)+' '+fmt(dims)+' simpleGrading (1 1 1)')
        cells+=dims[0]*dims[1]*dims[2]
        for idx,patch in [((0,3,2,1),bottom),((4,5,6,7),upper),((0,1,5,4),None),
                          ((1,2,6,5),None),((2,3,7,6),None),((3,0,4,7),None)]:
            v=tuple(ids[k] for k in idx)
            faces[tuple(sorted(v))].append((v,patch))
    axial=[(0,0),(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
    centres=[(P*(i+j/2),P*j*sqrt(3)/2) for i,j in axial]
    def tile(x,y,j):
        def ring(k,z):
            def point(t):
                a=(t+.5)*pi/3
                return x+radii[k]*cos(a),y+radii[k]*sin(a),z
            v=[vertex(point(i)) for i in range(6)]
            if 0<k<5:
                for i in range(6):arcs[v[i],v[(i+1)%6]]=fmt(point(i+.5))
            return v*2
        def section(k,z):
            if k==-1:
                q=ring(0 if j is not None else 5,z)
                return [[vertex((x,y,z)),q[i],q[i+1],q[i+2]] for i in range(0,6,2)]
            v,w=ring(k,z),ring(k+1,z)
            return [[v[i],w[i],w[i+1],v[i+1]] for i in range(6)]
        for a,b in zip(levels,levels[1:]):
            if j is None and a<0:continue
            nz=c['upstream'] if a<0 else max(1,round(c['axial']*(b-a)/H))
            for k in (range(-1,5) if j is not None else [-1]):
                if a<0 and k>1:continue
                if j is not None:
                    if g['well'] and a>=ztip and k<=0:continue
                    if g['sleeve'] and a>=zlo and b<=zhi and k==3:continue
                base=None
                if a<0:base='jet'+str(j)
                elif a==0 and (j is None or k>1):base='base'
                for lo,hi in zip(section(k,a),section(k,b)):
                    block(lo,hi,(n if k==-1 else counts[k],n,nz),base,'top' if b==H else None)
    for i in range(-rings,rings+1):
        for j in range(-rings,rings+1):
            if max(abs(i),abs(j),abs(i+j))<=rings:
                tile(P*(i+j/2),P*j*sqrt(3)/2,axial.index((i,j)) if (i,j) in axial else None)
    xyz=list(vertices);patches=defaultdict(list)
    for key,sides in faces.items():
        if len(sides)==2:
            assert all(p is None for _,p in sides)
            continue
        assert len(sides)==1
        v,patch=sides[0]
        if patch is None:
            vv=[xyz[i] for i in v]
            # Exposed lateral edges are exactly one hexagon apothem from the
            # nearest lattice centre. A wall is never on a tile's outer edge.
            mx,my=[sum(q[t] for q in vv)/4 for t in (0,1)]
            j0=round(2*my/(sqrt(3)*P))
            closest=min(hypot(mx-P*(i+j/2),my-P*j*sqrt(3)/2)
                        for j in range(j0-1,j0+2)
                        for i in range(round(mx/P-j/2)-1,round(mx/P-j/2)+2))
            patch='sides' if abs(closest-P/2)<1e-9 else 'wall'
        patches[patch].append(fmt(v))
    assert len(patches['sides'])==4*(12*rings+6)
    assert all(len(patches[f'jet{i}'])==15 for i in range(7))
    # Six bore patches per jet, optional sleeve with two axial sections,
    # then a circular tip (9 faces) and two sections of well.
    assert len(patches['wall'])==7*(6+36*g['sleeve']+21*g['well'])
    def group(name,seq):return name+'\n(\n'+'\n'.join(seq)+'\n);\n'
    body='scale 1;\n'+group('vertices',map(fmt,xyz))+group('blocks',blocks)
    body+=group('edges',[f'arc {i} {j} {p}' for (i,j),p in arcs.items()])
    entries=[]
    for name,parts in sorted(patches.items()):
        kind='wall' if name in ('base','wall') else 'patch'
        entries.append(name+'\n{ type '+kind+'; '+group('faces',parts)+'}')
    return body+group('boundary',entries)+'mergePatchPairs ();\n',centres,cells
