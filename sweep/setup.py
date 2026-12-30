"""Generic laboratory seven-jet parameter study with constant fluid properties.

The established mesh and scalar boundary conditions are reused.  This module
does not represent an installed reactor, and cannot validate a monitoring model.
"""
import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
from generate import generate

def replace(path, old, new):
    data = path.read_text()
    if old not in data:
        raise RuntimeError(f'Expected text missing from {path}: {old}')
    path.write_text(data.replace(old, new))

def rng_model(case, config):
    """Convert the generated SST case to the Foundation RNG k-epsilon model."""
    replace(case/'constant/momentumTransport', 'model kOmegaSST;', 'model RNGkEpsilon;')
    # The supplied cases all have positive through-flow.  RNG's Cmu is 0.0845.
    I = config['intensity']
    ell = config['length_over_D'] * config['D']
    def vals(u):
        k = 1.5 * (u * I)**2
        return math.sqrt(k)/(.09**.25*ell), .0845**.75*k**1.5/ell
    eps = case/'0/epsilon'
    old = case/'0/omega'
    old.rename(eps)
    replace(eps, 'object omega;', 'object epsilon;')
    replace(eps, 'dimensions [0 0 -1 0 0 0 0];', 'dimensions [0 2 -3 0 0 0 0];')
    replace(eps, 'omegaWallFunction', 'epsilonWallFunction')
    # Match the source generator values and replace the complete numeric tokens.
    for u in set(config['U'] + [sum(config['U'])/7]):
        omega, epsilon = vals(u)
        replace(eps, f'uniform {omega};', f'uniform {epsilon};')
    for file in ['system/fvSchemes', 'system/fvSolution']:
        replace(case/file, 'omega', 'epsilon')

def attach_slices(case, c):
    """Sample computed fields on a pair of planes at the final write."""
    path=case/'system/controlDict'
    data=path.read_text()
    planes={}
    d=c['D'];p=c['P'];h=c['H']
    # Locations strictly inside the open plenum; no solid guide hardware.
    axis=[-1.4*p+2.8*p*i/40 for i in range(41)]
    z=[.05*d+(min(h-.05*d,4*d)-.05*d)*i/40 for i in range(41)]
    planes['axialSlice']=[(x,0.,zz) for zz in z for x in axis]
    planes['probeSlice']=[(x,y,c['z_probe']) for y in axis for x in axis]
    end=data.rfind('}')
    fun=''
    for name,points in planes.items():
        fun+=f'''{name}
{{
 type probes;
 libs ("libsampling.so");
 fields (U tag0 tag1 tag2 tag3 tag4 tag5 tag6 tag7);
 interpolationScheme cellPoint;
 writeControl timeStep;
 writeInterval {c['iterations']};
 probeLocations
 (
'''
        fun+=''.join('  ('+' '.join(map(str,p))+')\n' for p in points)+');\n}\n'
    path.write_text(data[:end]+fun+data[end:])
    m=json.loads((case/'manifest.json').read_text())
    m['planes']=planes
    (case/'manifest.json').write_text(json.dumps(m,indent=2))

def material_properties(T):
    """Representative liquid-sodium properties using published correlations.

    SAS4A/SASSYS-1 manual section 12.13 equations 5, 7, 11, 12.
    Only constant-property forced-convection calculations are made.
    """
    if not 371.95 < T < 1000:
        raise ValueError('Reference temperature outside study interval')
    rho=1004.23-.21390*T-1.1046e-5*T*T
    d=2503.3-T
    cp=7.3898e5/d**2+3.1514e5/d+1134-.22153*d+1.1156e-4*d*d
    k=110.45-.065112*T+1.543e-5*T*T-2.4617e-9*T**3
    mu=3.6522e-5+.16626/T-45.6877/T**2+28733/T**3
    return dict(T_K=T,rho_kg_m3=rho,cp_J_kg_K=cp,k_W_m_K=k,mu_Pa_s=mu,nu=mu/rho,alpha=k/(rho*cp))

def prepare(config, speed, mesh, model, case, iterations=None):
    c=json.loads(Path(config).read_text())
    if not 0 <= speed <= 7:
        raise ValueError('Speed outside the study range')
    if speed == 0 and model != 'laminar':
        raise ValueError('Zero speed is a stationary diffusion reference only')
    if speed > 0 and model == 'laminar':
        raise ValueError('Laminar option is reserved for stationary diffusion reference')
    if c.get('classification')!='illustrative laboratory geometry':
        raise ValueError('This suite is for an illustrative research fixture')
    p=material_properties(c['reference_temperature_C']+273.15)
    c.update(U=[speed if speed else 1.]*7,nu=p['nu'],alpha=p['alpha'],sweep_m_s=None,
             material=p,turbulence_model=model)
    if mesh=='coarse':
        c.update(n=3,radial=4,axial=24,upstream=8)
    elif mesh=='medium':
        c.update(n=4,radial=5,axial=32,upstream=11)
    else:
        raise ValueError(mesh)
    c['iterations']=iterations if iterations is not None else c['iterations']
    c['mesh_label']=mesh
    # The original generator requires positive velocity.  For the stationary
    # reference replace its placeholder fields with the explicit zero-flow BC.
    if speed==0:
        c['closure']='constantPrt'
    generate(c,case)
    if speed==0:
        f=case/'constant/momentumTransport'
        f.write_text(f.read_text().split('simulationType')[0]+'simulationType laminar;\n')
        replace(case/'0/U','value uniform (0 0 1.0);','value uniform (0 0 0);')
        for name in ('k','omega','nut'):
            (case/('0/'+name)).unlink()
        for j in range(9):
            f=case/f'0/tag{j}'
            v=([int(i==j) for i in range(8)] if j<8 else [.13,.81,.28,.72,.33,.56,.46,.23])[7]
            replace(f,f'type inletOutlet; inletValue uniform {v}; value uniform {v};',f'type fixedValue; value uniform {v};')
        c['U']=[0.]*7
        c['stationary_reference']='No buoyancy; maintained temperatures on all source and ambient reservoir boundaries'
        m=json.loads((case/'manifest.json').read_text())
        m['inputs']=c
        (case/'manifest.json').write_text(json.dumps(m,indent=2))
    elif model=='RNGkEpsilon':
        rng_model(case,c)
    elif model!='kOmegaSST':
        raise ValueError(model)
    attach_slices(case,c)
    print('study material',p,'Re',speed*c['D']/p['nu'],'Pr',p['nu']/p['alpha'])

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--config',default='sweep/config.json')
    a.add_argument('--speed',required=True,type=float)
    a.add_argument('--mesh',choices=['coarse','medium'],default='coarse')
    a.add_argument('--model',choices=['RNGkEpsilon','kOmegaSST','laminar'],default='RNGkEpsilon')
    a.add_argument('--iterations',type=int)
    a.add_argument('--case',default='verifyCase')
    p=a.parse_args()
    prepare(p.config,p.speed,p.mesh,p.model,Path(p.case),p.iterations)
