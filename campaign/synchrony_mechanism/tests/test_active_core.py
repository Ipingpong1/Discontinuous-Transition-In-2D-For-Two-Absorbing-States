"""A translated active disk has the same resolved core, including across a seam."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from droplet_montages import active_core
n=128;L=4096;b=L/n;x=(np.arange(n)+.5)*b;yy,xx=np.meshgrid(x,x,indexing='ij')
disk=(xx-L/2)**2+(yy-L/2)**2<600**2
density=np.where(disk,.2,0.);spin=np.where(disk,0.,1.)
a=active_core(density,spin,L,.2)
c=active_core(np.roll(density,(53,61),(0,1)),np.roll(spin,(53,61),(0,1)),L,.2)
assert a['defined'] and c['defined']
for field in ('equimolar_radius','core_activity','core_aligned_spin','core_activity_ratio'):
    np.testing.assert_allclose(a[field],c[field],atol=1e-12)
assert np.isclose(a['core_activity_ratio'],1) and a['core_aligned_spin']==0
assert not active_core(np.zeros_like(density),spin,L,.2)['defined']
assert not active_core(np.full_like(density,.2),spin,L,.2)['defined']
print('PERIODIC_ACTIVE_CORE_CHECK_PASSED')
