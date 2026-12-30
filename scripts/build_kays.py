"""Build a separately named FOAM-12 thermal transport function from installed GPL sources.
No changes are made to the installation. Keep the generated GPL notices.
"""
import os, shutil, subprocess
from pathlib import Path
if os.environ.get('WM_PROJECT_VERSION')!='12':raise RuntimeError('Source Foundation OpenFOAM 12 first')
src=Path(os.environ['FOAM_SRC'])/'functionObjects/solvers'
dst=Path('build/kaysTransport')
(dst/'Make').mkdir(parents=True,exist_ok=True)
shutil.copyfile(src/'Make/options',dst/'Make/options')
(dst/'Make/files').write_text('kaysTransport.C\n\nLIB = $(FOAM_USER_LIBBIN)/libsevenJetKays\n')
for ext in ['C','H']:
    code=(src/'scalarTransport'/('scalarTransport.'+ext)).read_text()
    if ext=='C':
        marker='return alphal_*turbulence.nu() + alphat_*turbulence.nut();'
        if code.count(marker)!=1:raise RuntimeError('Unexpected OpenFOAM source version')
        code=code.replace(marker,'''// Modified for low-Pr forced-flow thermal tags.
        // Pr_t = 0.8 + 0.7/Pe_t, Pe_t = nut/alpha.
        // Equivalent algebraic form avoids division by zero at walls.
        const tmp<volScalarField> molecular = alphal_*turbulence.nu();
        const tmp<volScalarField> eddy = turbulence.nut();
        return molecular() + sqr(eddy())/(0.8*eddy() + 0.7*molecular());''')
    code=code.replace('scalarTransport','kaysTransport')
    (dst/('kaysTransport.'+ext)).write_text('// Modified thermal diffusivity, 2026. Viscosity mode ignores alphat.\n'+code)
subprocess.run(['wmake','libso'],cwd=dst,check=True)
