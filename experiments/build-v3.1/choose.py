from pathlib import Path
from union import combine
from uncut import full
import sys,gemmi as g
def raw(p,e):
 out=p/'allfrags';out.mkdir(exist_ok=True);dest=out/(e+'.cif')
 if not dest.exists():full(p,e).make_mmcif_document().write_file(str(dest))
 return dest
