"""Regenerate the synthetic verification table from archived CI summaries."""
import math,json,sys
from pathlib import Path

names=['stock','coarse','medium','fine','extent','unequal',
       'linear-coarse','linear-medium','linear-fine','open','sleeve','well']

def compare(data):
    lines=['| Case | Cells | Self (%) | Six neighbours (%) | Ambient (%) | Flux imbalance | Steady screen |',
           '|---|---:|---:|---:|---:|---:|---|']
    for name in names:
        if name not in data:continue
        d=data[name];row=d['central_probe_tags']
        assert d['type']=='synthetic CI test only' and len(row)==8
        assert abs(sum(row[1:7])-d['central_neighbour_sum'])<1e-10
        assert abs(sum(row)-1)<=d['max_probe_closure_error']+1e-10
        assert all(math.isfinite(v) for v in row)
        lines.append(f"| {name} | {d['cells']:,} | {100*row[0]:.5f} | {100*sum(row[1:7]):.5f} | {100*row[7]:.5f} | {d['relative_flux_imbalance']:.2e} | {'Pass' if d['steady_screen'] else 'Review'} |")
    lines+=['','Changes in the central probe’s six-neighbour share are given in percentage points and relative to the first case in each pair.','']
    for a,b in [('coarse','medium'),('medium','fine'),('linear-coarse','linear-medium'),
                ('linear-medium','linear-fine'),('fine','linear-fine'),('coarse','extent'),
                ('coarse','stock'),('open','sleeve'),('sleeve','well')]:
        if a not in data or b not in data:continue
        start,end=[data[x]['central_neighbour_sum'] for x in (a,b)]
        relative=f'{100*(end/start-1):+.2f}%' if start>1e-12 else 'undefined'
        lines.append(f'- {a} to {b} changes the share by {100*(end-start):+.5f} percentage points ({relative}).')
    lines+=['','Maximum errors across the cases listed above','']
    for key in ('relative_flux_imbalance','max_probe_closure_error','max_probe_holdout_error','last20_probe_drift'):
        lines.append(f'- {key} = {max(d[key] for d in data.values()):.3g}')
    return '\n'.join(lines)

if __name__=='__main__':
    path=Path(sys.argv[1]) if len(sys.argv)>1 else Path('docs/synthetic-results.json')
    print(compare(json.loads(path.read_text())))
