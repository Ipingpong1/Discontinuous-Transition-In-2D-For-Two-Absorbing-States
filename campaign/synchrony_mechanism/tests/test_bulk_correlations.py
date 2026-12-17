"""Compare Fourier covariances with direct periodic spatial averages."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from bulk_correlations import covariance,radial_profile,first_crossing

rng=np.random.default_rng(273);field=rng.normal(size=(32,32));centered=field-field.mean()
cov=covariance(field)
for shift in ((0,0),(1,0),(0,3),(7,9),(31,30)):
    direct=np.mean(centered*np.roll(centered,shift,axis=(0,1)))
    np.testing.assert_allclose(cov[shift],direct,atol=1e-13)
np.testing.assert_allclose(covariance(3-field),cov,atol=1e-13)
assert radial_profile(np.ones((32,32)),32)[1] is None
assert first_crossing([0,1],[1,.5],level=.75)==.5
assert first_crossing([0,1],[1,.5],level=.1) is None
print('BULK_SPATIAL_COVARIANCE_CHECK_PASSED')
