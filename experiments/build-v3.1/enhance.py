from density import modify
import gemmi as g,numpy as np
def enhance(path):
 m=g.read_mtz_file(path)
 if m.resolution_high()>=2.5:modify(m)
 t=m.make_1_d2_array()
 # moderate relative sharpening
 m.array[:,3]*=np.exp(.72*t/t.max())
 m.write_to_file(path)
