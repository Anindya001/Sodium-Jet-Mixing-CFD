"""Numerical conditioning and cross-grid checks on synthetic OpenFOAM maps.

The ambient scalar is assumed known. Test a coarser inverse against finer
forward data at equal physical conditions. No measured temperatures are used.
"""
import json
from pathlib import Path
import numpy as np

def partition(d):
    # Shape of synthetic fixture: seven axes and eight independent sources.
    A=np.asarray(d['probe_rows'],dtype=float)
    if A.shape!=(7,8) or not np.isfinite(A).all():raise ValueError('Invalid influence matrix')
    if not d['steady_screen'] or d['relative_flux_imbalance']>1e-4:
        raise ValueError('Unsettled or unbalanced solution')
    if np.max(abs(A.sum(axis=1)-1))>1e-6 or A.min() < -1e-6 or A.max()>1+1e-6:
        raise ValueError('Influence rows outside numerical bounds')
    if np.linalg.matrix_rank(A[:,:7])<7:raise ValueError('Singular jet block')
    return A[:,:7], A[:,7]

def compare_maps(fitted,reference):
    B,b=partition(fitted)
    C,c=partition(reference)
    # E acts on the complete eight-component vector. The ambient contribution
    # used in the subtraction is evaluated with the fitted model.
    E=np.linalg.solve(B,np.column_stack((C-B,c-b)))
    # Max absolute component over all eight inputs in [0,1]. This equals
    # the larger sum of positive or absolute negative entries in any row.
    bound=max(np.maximum(E,0).sum(1).max(),np.maximum(-E,0).sum(1).max())
    patterns=np.array([[int(v) for v in f'{k:08b}'] for k in range(256)],float)
    y=C@patterns[:,:7].T+np.outer(c,patterns[:,7])
    x=np.linalg.solve(B,y-np.outer(b,patterns[:,7]))
    err=np.max(abs(x-patterns[:,:7].T))
    np.testing.assert_allclose(bound,err,atol=1e-12,rtol=1e-10)
    return float(bound)

def report(data):
    print('## Synthetic inverse sensitivity\n')
    print('The last column is the largest change in any reconstructed jet temperature for a unit error in the assumed ambient temperature, with the probe readings held fixed. The condition number applies to the seven jet columns alone.\n')
    print('| Case | 2-norm condition number | Maximum ambient sensitivity (K/K) |')
    print('|---|---:|---:|')
    for name,d in sorted(data.items()):
        B,b=partition(d)
        assert compare_maps(d,d)<1e-12
        print(f'| {name} | {np.linalg.cond(B):.5f} | {np.max(abs(np.linalg.solve(B,b))):.6f} |')
    print('\nThe following test uses the second map to generate seven readings, then the first map to reconstruct the jet temperatures with a known ambient temperature. It enumerates the 256 corners of the unit cube of source temperatures and independently checks the analytical maximum. The result is the largest discrepancy over all seven reconstructed jets expressed as a percentage of the unit source span. It quantifies disagreement between numerical maps only.\n')
    print('| Inverse map | Forward map | Maximum discrepancy (% of span) |')
    print('|---|---|---:|')
    for a,b in [('coarse','medium'),('medium','fine'),('linear-coarse','linear-medium'),
                ('linear-medium','linear-fine'),('fine','linear-fine'),('coarse','stock'),
                ('coarse','extent'),('open','sleeve'),('sleeve','well')]:
        if a in data and b in data:
            print(f'| {a} | {b} | {compare_maps(data[a],data[b])*100:.4f} |')

if __name__=='__main__':
    report(json.loads(Path('docs/synthetic-results.json').read_text()))
