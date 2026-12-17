"""Check measured moment identities against full enumeration of flip outcomes."""
from itertools import product
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from common import probabilities
from reduce_micro import exact,fields

rng=np.random.default_rng(721)
for g in (np.zeros((3,3),np.uint8),rng.integers(0,2,(3,3),dtype=np.uint8),np.eye(3,dtype=np.uint8)):
    j=np.zeros(g.shape,np.uint8)
    for dy,dx in product((-1,0,1),repeat=2):
        if dy or dx:j += g != np.roll(g,(dy,dx),(0,1))
    m0,a0=[x.mean() for x in fields(g)]
    for r in (1,.9,.5,.25):
        p=np.floor(np.array(probabilities(.04594,r))*2**32+.5)/2**32
        sitep=p[j]
        em=ea=emm=total=0.
        for bits in product((0,1),repeat=9):
            flip=np.array(bits,dtype=np.uint8).reshape(3,3)
            probability=np.prod(np.where(flip,sitep,1-sitep))
            m,a=[x.mean(dtype=np.float64) for x in fields(g^flip)]
            em+=probability*m;ea+=probability*a;emm+=probability*m*m;total+=probability
        # Compute baseline in float64, matching exact algebra rather than float32 output.
        m0,a0=[x.mean(dtype=np.float64) for x in fields(g)]
        e=exact(g,.04594,r)
        assert abs(total-1)<1e-12
        assert abs((em-m0)/r-e['dm'].mean())<1e-12
        assert abs((ea-a0)/r-e['da'].mean())<1e-12
        assert abs((emm-em*em)/r-e['variance_rate'].sum()/81)<1e-12
print('EXACT_MOMENT_IDENTITIES_PASSED')
