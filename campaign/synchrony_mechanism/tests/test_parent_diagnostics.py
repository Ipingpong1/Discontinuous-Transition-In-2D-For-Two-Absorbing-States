from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from parent_diagnostics import histogram,response
from reduce_micro import exact
rng=np.random.default_rng(987)
for shape in ((16,64),(18,128),(65,64)):
    g=rng.integers(0,2,shape,dtype=np.uint8)
    for chunk in (1,7,256):
        counts,signed,pairs=histogram(g,chunk)
        for r in (.25,.9,1):
            e=exact(g,.04178,r)
            assert np.array_equal(counts,e['j_hist'])
            assert np.array_equal(signed,e['j_signed'])
            assert np.array_equal(pairs,e['pair_hist'])
            v=response(counts,signed,pairs,.04178,r)
            assert abs(v['rho_drift']-e['da'].mean())<1e-14
            assert abs(v['dm_rate']-e['dm'].mean())<1e-14
            assert abs(v['dm_variance_rate']-e['variance_rate'].sum()/g.size**2)<1e-14
            assert abs(v['rho_pair_correction']-2*(v['double_unlike_rate']-v['double_like_rate']))<1e-14
print('PARENT_HISTOGRAM_AND_MOMENT_CHECKS_PASSED')
