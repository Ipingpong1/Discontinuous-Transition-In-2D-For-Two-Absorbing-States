"""A reference invaded by the absorbing front must not produce zero velocity."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analyze import front_widths,front_fitting_mask

L=128;times=np.array([50.,100.,150.,200.])
true=np.array([64,80,100,128])
rho=np.full((4,L,L),.2)
for k,width in enumerate(true):rho[k,(L-width)//2:(L+width)//2,:]=0
width,ref,local=front_widths(rho,L,0,times,(times,np.full(4,.2)))
assert np.allclose(width,true)
old,_,_=front_widths(rho,L,0,times)
assert np.isclose(old[2],3*L/4)  # formerly a false plateau as the band grows
assert not front_fitting_mask(old,times,L)[2]
assert front_fitting_mask(width,times,L).tolist()==[True,False,False,False]
assert np.isnan(old[3]) and width[3]==L
rotated=np.swapaxes(rho,1,2)
assert np.allclose(front_widths(rotated,L,1,times,(times,np.full(4,.2)))[0],true)
# A noisy exit followed by re-entry must not select later fluctuations.
times=np.array([0.,25.,50.,75.,100.]);width=np.array([64.,65.,10.,62.,61.])
assert front_fitting_mask(width,times,L).tolist()==[False,True,False,False,False]
times=np.array([0.,5.,25.,50.,100.])
assert not front_fitting_mask(np.array([64.,10.,62.,63.,64.]),times,L).any()
# Long-lived fronts never leaving the safe range retain the original late fit.
assert front_fitting_mask(np.full(5,64.),times,L).tolist()==[False,False,True,True,True]
print('FRONT_REFERENCE_CONTAMINATION_CHECK_PASSED')
