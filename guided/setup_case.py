"""Synthetic obstruction sensitivity cases, with matching no-solid reference."""
import json, sys
from pathlib import Path
from geometry import build
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import generate

def setup(kind,dest):
    if kind not in ('open','sleeve','well'):raise ValueError(kind)
    c=json.loads(Path('config/synthetic.json').read_text())
    c['closure']='Kays'
    c['guide']=dict(sleeve=kind!='open',well=kind=='well',sleeve_id=.13,
                    sleeve_od=.15,well_od=.035,sleeve_bottom=.12,
                    sleeve_top=.45,well_tip=.25)
    original=generate.build
    try:
        generate.build=build
        generate.generate(c,dest)
    finally:
        generate.build=original
if __name__=='__main__':setup(sys.argv[1],Path('verifyCase'))
