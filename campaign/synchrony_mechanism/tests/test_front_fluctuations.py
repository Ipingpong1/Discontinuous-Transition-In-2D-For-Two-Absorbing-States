"""Pure constant-speed motion must not be counted as interface fluctuations."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from front_fluctuations import detrended_msd
t=np.arange(40)*50000.
out=detrended_msd(t,800.+.0001*t)
assert np.isclose(out['drift'],.0001)
assert max(x['msd'] for x in out['increments'])<1e-20
wiggle=np.sin(np.arange(40)*.7)
a=detrended_msd(t,wiggle);b=detrended_msd(t,wiggle+800.+.0001*t)
np.testing.assert_allclose([x['msd'] for x in a['increments']],[x['msd'] for x in b['increments']],atol=1e-12)
assert [x['lag'] for x in a['increments']]==[50000.,100000.,200000.,400000.]
extra=detrended_msd(np.append(t,t[-1]+10),np.append(wiggle,wiggle[-1]))
assert extra['discarded_short_gap_times']==[t[-1]+10]
np.testing.assert_allclose([x['msd'] for x in a['increments']],[x['msd'] for x in extra['increments']],atol=1e-12)
print('FRONT_FLUCTUATION_DRIFT_INVARIANCE_PASSED')
