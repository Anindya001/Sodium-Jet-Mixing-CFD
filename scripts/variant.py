"""Synthetic CI variants share the same flow and thermal inputs."""
import json,sys
from pathlib import Path
from generate import generate
kind=sys.argv[1]
higher=kind.startswith('linear-')
if higher:kind=kind[len('linear-'):]
c=json.loads(Path('config/synthetic.json').read_text())
if kind not in ('stock','coarse','medium','fine','extent','unequal'):raise ValueError(kind)
if kind!='stock':c['closure']='Kays'
if kind=='medium':c.update(n=4,radial=5,axial=32,upstream=11)
if kind=='fine':c.update(n=6,radial=8,axial=48,upstream=16,iterations=360)
if kind=='extent':c.update(rings=3,H=0.8,axial=32)
if kind=='unequal':c.update(U=[.8,1,1.05,1,.95,1,1])
if higher:c['thermal_scheme']='linearUpwind grad(tag)'
generate(c,Path('verifyCase'))
