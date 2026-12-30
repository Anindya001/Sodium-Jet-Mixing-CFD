"""Generate a forced-convection verification case for Foundation OpenFOAM 12."""
import argparse, json, math
from pathlib import Path
from mesh import build

def generate(c,root):
    body,centres,cells=build(c)
    if root.exists():raise FileExistsError('Use a fresh case directory')
    speeds=c['U'];I=c['intensity'];ell=c['D']*c['length_over_D']
    if not (len(speeds)==7 and min(speeds)>0 and 0<I<1 and min(ell,c['nu'],c['alpha'],c['Prt'])>0
            and type(c['iterations'])==int and c['iterations']>0):raise ValueError('Invalid flow inputs')
    if c['sweep_m_s'] is not None:raise ValueError('CI generates only one synthetic case')
    if c['scheme'] not in ['upwind','linearUpwind grad(U)']:raise ValueError('Unknown momentum scheme')
    scalar_scheme=c.get('thermal_scheme','upwind')
    if scalar_scheme not in ('upwind','linearUpwind grad(tag)'):raise ValueError('Unknown thermal scheme')
    probes=[(x+dx,y+dy,c['z_probe']) for dx,dy in c['probe_offsets'] for x,y in centres]
    if not probes or any(math.hypot(*p)>=c['P']/2 for p in c['probe_offsets']):raise ValueError('Invalid probe offsets')
    def write(path,body,cls='dictionary'):
        f=root/path;f.parent.mkdir(parents=True,exist_ok=True)
        f.write_text('FoamFile\n{\n version 2.0; format ascii; class '+cls+'; object '+f.name+';\n}\n'+body+'\n')
    write('system/blockMeshDict',body)
    write('constant/physicalProperties','viscosityModel constant;\nnu [0 2 -1 0 0 0 0] '+str(c['nu'])+';')
    write('constant/momentumTransport','simulationType RAS;\nRAS { model kOmegaSST; turbulence on; printCoeffs on; }')
    def ko(u):
        k=1.5*(u*I)**2
        return k,math.sqrt(k)/(.09**.25*ell)
    k0,w0=ko(sum(speeds)/7)
    initial={'U':'(0 0 0)','p':0,'nut':0,'k':k0,'omega':w0}
    dims={'U':'1 -1','p':'2 -2','nut':'2 -1','k':'2 -2','omega':'0 -1'}
    def fixed(v):return f'type fixedValue; value uniform {v};'
    def back(v):return f'type inletOutlet; inletValue uniform {v}; value uniform {v};'
    def field(name,dim,init,bc):
        data='dimensions [0 '+dim+' 0 0 0 0];\ninternalField uniform '+str(init)+';\nboundaryField\n{\n'
        data+=''.join(f'{key} {{ {value} }}\n' for key,value in bc.items())+'}'
        write('0/'+name,data,'volVectorField' if name=='U' else 'volScalarField')
    zero='type zeroGradient;';calc='type calculated; value uniform 0;'
    for name in initial:
        bc={}
        for j,u in enumerate(speeds):
            k,w=ko(u)
            bc['jet'+str(j)]={'U':fixed(f'(0 0 {u})'),'p':zero,'nut':calc,'k':fixed(k),'omega':fixed(w)}[name]
        for key in ['base','wall']:
            bc[key]={'U':'type noSlip;','p':zero,'nut':'type nutkWallFunction; value uniform 0;',
                     'k':f'type kqRWallFunction; value uniform {k0};','omega':f'type omegaWallFunction; value uniform {w0};'}[name]
        for key in ['sides','top']:
            bc[key]={'U':'type pressureInletOutletVelocity; value uniform (0 0 0);',
                     'p':'type totalPressure; p0 uniform 0; value uniform 0;',
                     'nut':calc,'k':back(k0),'omega':back(w0)}[name]
        field(name,dims[name],initial[name],bc)
    weights=[.13,.81,.28,.72,.33,.56,.46,.23]
    for j in range(9):
        vals=[int(i==j) for i in range(8)] if j<8 else weights
        bc={'jet'+str(i):fixed(vals[i]) for i in range(7)}
        bc.update(base=zero,wall=zero,sides=back(vals[7]),top=back(vals[7]))
        field('tag'+str(j),'0 0',vals[7],bc)
    write('system/fvSchemes','''ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; grad(U) cellLimited Gauss linear 1; }
divSchemes
{
 default none;
 div(phi,U) bounded Gauss '''+c['scheme']+''';
 div(phi,k) bounded Gauss upwind;
 div(phi,omega) bounded Gauss upwind;
 div((nuEff*dev2(T(grad(U))))) Gauss linear;
 div(phi,tag) bounded Gauss '''+scalar_scheme+''';
}
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
wallDist { method meshWave; }''')
    write('system/fvSolution','''solvers
{
 p { solver GAMG; tolerance 1e-9; relTol 0.02; smoother GaussSeidel; }
 "(U|k|omega)" { solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.05; }
 tag { solver PBiCGStab; preconditioner DILU; tolerance 1e-11; relTol 0.005; }
}
SIMPLE { nNonOrthogonalCorrectors 1; }
relaxationFactors
{
 fields { p 0.25; }
 equations { U 0.65; k 0.55; omega 0.55; tag 0.85; }
}''')
    closure=c['closure']
    if closure not in ('constantPrt','Kays'):raise ValueError('Unknown heat transport closure')
    thermal,lib=('kaysTransport','libsevenJetKays') if closure=='Kays' else ('scalarTransport','libsolverFunctionObjects')
    fun=''
    for j in range(9):
        fun+=f'''transport{j}
{{
 type {thermal};
 libs ("{lib}.so");
 field tag{j};
 schemesField tag;
 diffusivity viscosity;
 alphal {c['alpha']/c['nu']};
 alphat {1/c['Prt']};
 nCorr 0;
}}
'''
    fun+='''sensors
{
 type probes;
 libs ("libsampling.so");
 fields (U tag0 tag1 tag2 tag3 tag4 tag5 tag6 tag7 tag8);
 interpolationScheme cellPoint;
 writeControl timeStep;
 writeInterval 1;
 probeLocations
 (
'''+''.join('  ('+' '.join(map(str,p))+')\n' for p in probes)+');\n}\n'
    write('system/controlDict',f'''application foamRun;
solver incompressibleFluid;
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {c['iterations']};
deltaT 1;
writeControl timeStep;
writeInterval {c['iterations']};
writeFormat ascii;
writePrecision 12;
runTimeModifiable false;
functions
{{
{fun}
}}''')
    meta=dict(inputs=c,cells=cells,centres=centres,probes=probes,weights=weights,
              relative_area_deficit=1-math.sin(math.pi/(3*c['n']))/(math.pi/(3*c['n'])))
    (root/'manifest.json').write_text(json.dumps(meta,indent=2))
    print('Cells',cells,'nominal polygonal inlet area error',meta['relative_area_deficit'])
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--config',default='config/synthetic.json');p.add_argument('--case',default='verifyCase')
    a=p.parse_args();generate(json.loads(Path(a.config).read_text()),Path(a.case))
