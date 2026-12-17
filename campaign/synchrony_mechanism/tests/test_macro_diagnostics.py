"""A coarsening reference is not a stationary phase; extinction is cadence bounded."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from analyze import reference_screen,extinction_bracket,screened_front_groups,coarse_spin_stats,growth_background_screen,droplet_group_completion,droplet_fitting_mask,droplet_window_fates

t=np.linspace(0,100,101)
stable=np.column_stack((t,np.zeros_like(t),np.full_like(t,.2)))
assert reference_screen(stable)['eligible']
decaying=stable.copy();decaying[:,2]=.2*np.exp(-t/40)
assert not reference_screen(decaying)['eligible']
assert reference_screen(decaying)['reason']=='reference still changing'
unresolved=stable.copy();unresolved[:,2]=.001
assert not reference_screen(unresolved)['eligible']
assert extinction_bracket(stable,.5) is None
absorbed=stable.copy();absorbed[37:,2]=0
assert extinction_bracket(absorbed,.5)==[18.,18.5]
assert extinction_bracket(absorbed,1)==[36.,37.]
planned=[dict(id=f'front_{i}',kind='evolve',geometry='front',r=1.,refresh=.5,q=.04,L=512) for i in range(4)]
rows=[dict(x,front_speed_eligible=True) for x in planned]
assert len(screened_front_groups(rows,planned)[1])==4
rows[0]['front_speed_eligible']=False
assert screened_front_groups(rows,planned)[1]==[]  # No selected stable subset.
assert screened_front_groups(rows[1:],planned)[1]==[]  # Nor an unfinished group.
large=[dict(t,id=t['id']+'_large',L=1024) for t in planned]
reports,accepted=screened_front_groups(rows+[dict(t,front_speed_eligible=True) for t in large],planned+large)
assert {r['L']:r['eligible'] for r in reports}=={512:False,1024:True}
assert len(accepted)==4 and all(r['L']==1024 for r in accepted)
# Two macroscopic opposite domains have zero net magnetization but large
# block order. A uniformly biased field has no spatial variance instead.
counts=np.full((2,8,8),12,dtype=np.uint16)
counts[0,:4]=0;counts[0,4:]=16
moments=coarse_spin_stats(counts,4,(8,16,32))
assert moments['global_m']==[0.,.5]
assert moments['block_m2']['8']==[1.,.25]
assert moments['block_spatial_variance']['8']==[1.,0.]
assert moments['block_m2']['32']==[0.,.25]
controls=[dict(kind='evolve',geometry='bulk',r=.5,refresh=0.,q=.0413,L=512,parent=i,
               reference_screen=dict(eligible=True)) for i in range(4)]
assert growth_background_screen(controls,set(range(4)),.5,0.,.0413,512)['eligible']
assert not growth_background_screen(controls[:3],set(range(4)),.5,0.,.0413,512)['eligible']
other_size=[dict(t,L=1024) for t in controls]
assert not growth_background_screen(controls[:3]+other_size,set(range(4)),.5,0.,.0413,512)['eligible']
controls[3]['reference_screen']['eligible']=False
assert not growth_background_screen(controls,set(range(4)),.5,0.,.0413,512)['eligible']
drops=[dict(id=f'drop_{p}_{R}',kind='evolve',geometry='drop',r=.5,refresh=0.,q=.0413,L=512,parent=p,R=R)
       for p in range(4) for R in (32,48,64,80)]
partial=[t for t in drops if t['R']!=80]
assert not droplet_group_completion(partial,drops,.5,0.,.0413,512)['complete']
assert droplet_group_completion(drops,drops,.5,0.,.0413,512)['complete']
assert not droplet_group_completion(partial+[dict(t,L=1024) for t in drops],drops,.5,0.,.0413,512)['complete']
# A radius exits before the late fit begins, then re-enters. No later slope
# should be selected from that trajectory. Check both disappearance and escape.
radius=np.full_like(t,50.)
assert np.array_equal(droplet_fitting_mask(radius,t,5,100),t>=15)
for value in (5.,95.,np.nan):
    excursion=radius.copy();excursion[5]=value
    assert not droplet_fitting_mask(excursion,t,5,100).any()
late=radius.copy();late[40]=5.
assert np.array_equal(droplet_fitting_mask(late,t,5,100),(t>=15)&(t<40))
initial=radius.copy();initial[0]=5.
assert not droplet_fitting_mask(initial,t,5,100).any()
# A lost seed remains in the denominator and an unfinished radius group is
# explicitly incomplete. A window exit must not masquerade as exact extinction.
planned_drop=[dict(id=f'drop_{p}',kind='evolve',geometry='drop',r=.75,refresh=0.,q=.04349,L=8192,R=512) for p in range(2)]
resolved=dict(planned_drop[0],R0=512,R_initial=512.,R_end=600.,radial_speed=1.,reference_screen=dict(eligible=True))
unresolved=dict(planned_drop[1],R0=512,R_initial=512.,R_end=None,reference_screen=dict(eligible=False),radius_first_exit=dict(reason='reference unresolved'))
report=droplet_window_fates([resolved,unresolved],planned_drop)[0]
assert report['complete'] and report['completed']==2 and report['no_resolved_late_slope']==1
assert report['window_exit_counts']=={'no observed exit':1,'reference unresolved':1}
assert report['defined_endpoint_comparisons']==1 and report['larger_final_radius']==1
assert not droplet_window_fates([resolved],planned_drop)[0]['complete']
print('MACRO_REFERENCE_AND_EXTINCTION_CHECK_PASSED')
