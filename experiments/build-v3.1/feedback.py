import numpy as np,gemmi as g
def correct(m,model):
 s=g.read_structure(str(model))
 for chain in s[0]:
  for r in chain:
   for atom in r:atom.b_iso=28 if r.name!='UNK' else 48
   if r.name!='GLY':
    n,a,c=[np.array(list(r[k][0].pos)) for k in ['N','CA','C']]
    b=a-n;d=c-a
    p=a-.58273431*np.cross(b,d)+.56802827*b-.54067466*d
    atom=g.Atom();atom.name='CB';atom.element=g.Element('C');atom.pos=g.Position(*p);atom.b_iso=42;r.add_atom(atom)
 calc=g.DensityCalculatorX();calc.d_min=m.resolution_high();calc.rate=1.5;calc.set_grid_cell_and_spacegroup(s);calc.put_model_density_on_grid(s[0])
 a=m.array;h=a[:,:3].astype('i');fc=g.transform_map_to_f_phi(calc.grid).get_value_by_hkl(h)
 mask=~m.spacegroup.operations().centric_flag_array(h).astype(bool)
 obs=a[:,3]*np.exp(1j*np.deg2rad(a[:,4]))
 for idx in np.array_split(m.make_1_d2_array().argsort(),18):
  u=obs[idx]/np.sqrt(np.mean(abs(obs[idx])**2))
  v=fc[idx]/np.sqrt(np.mean(abs(fc[idx])**2))
  cc=np.clip((u*v.conj()).real.mean()/.81,.05,.88)
  obs[idx]=u+.78*cc/(1-cc**2)*abs(u)**2*v
 a[mask,4]=np.angle(obs[mask],deg=True)
 m.array[:,3]*=np.exp(.45*m.make_1_d2_array()*m.resolution_high()**2)
 return m
