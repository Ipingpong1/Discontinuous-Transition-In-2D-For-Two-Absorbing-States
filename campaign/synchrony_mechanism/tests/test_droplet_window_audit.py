"""A safe area radius can conceal a protrusion beyond the measurement disk."""
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from droplet_window_audit import component_geometry

xy=np.arange(64)+.5-32
field=np.zeros((64,64))
field[np.hypot(xy[:,None],xy[None,:])<12]=1
g=component_geometry(field,1,18,23,.9)
assert g['outside_window_fraction']==0 and g['contains_center_block'] and not g['touches_box_edge']
field[30:34,40:59]=1
g=component_geometry(field,1,18,23,.9)
assert g['outside_window_fraction']>0 and g['in_far_reference_fraction']>0
assert np.sqrt(g['component_area']/np.pi)<18  # Equimolar radius alone misses clipping.
field[30:34,59:64]=1
assert component_geometry(field,1,18,23,.9)['touches_box_edge']
assert component_geometry(np.zeros((64,64)),1,18,23,.9) is None
print('DROPLET_WINDOW_GEOMETRY_CHECKS_PASSED')
