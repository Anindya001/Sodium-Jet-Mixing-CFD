"""Additional diffusion and thermal-discretisation sensitivity cases."""
import argparse
import json
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'sweep'))
from setup import prepare, replace

if __name__=='__main__':
    a=argparse.ArgumentParser()
    a.add_argument('--speed',type=float,required=True)
    a.add_argument('--mesh',choices=['coarse','medium'],required=True)
    a.add_argument('--iterations',type=int,required=True)
    p=a.parse_args()
    case=Path('verifyCase')
    model='laminar' if p.speed==0 else 'RNGkEpsilon'
    prepare('sweep/config.json',p.speed,p.mesh,model,case,p.iterations)
    m=json.loads((case/'manifest.json').read_text())
    if p.speed==0:
        # Eliminate relative-tolerance truncation and under-relaxation for
        # the pure-diffusion linear system.
        replace(case/'system/fvSolution',
                'tag { solver PBiCGStab; preconditioner DILU; tolerance 1e-11; relTol 0.005; }',
                'tag { solver PBiCGStab; preconditioner DILU; tolerance 1e-12; relTol 0; maxIter 2000; }')
        replace(case/'system/fvSolution','tag 0.85;','tag 1;')
        m['inputs']['diffusion_linear_solver']='absolute tolerance 1e-12, no relaxation'
    else:
        # Linear first-order scalar operator preserves superposition.  Used
        # for numerical diffusion comparison only; never clip negative tags.
        replace(case/'system/fvSchemes',
                'div(phi,tag) bounded Gauss linearUpwind grad(tag);',
                'div(phi,tag) bounded Gauss upwind;')
        m['inputs']['thermal_scheme']='upwind'
    (case/'manifest.json').write_text(json.dumps(m,indent=2))
