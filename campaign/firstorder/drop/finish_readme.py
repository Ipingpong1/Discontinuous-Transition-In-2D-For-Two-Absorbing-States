"""Last edits of the README section of the second series: job state, summary, storage.

    python3 finish_readme.py "STATE OF THE QUENCH JOBS" "STORAGE TEXT"
"""
import sys
from pathlib import Path

p = Path(__file__).resolve().parent.parent / "README.md"
s = p.read_text()
state, storage = sys.argv[1], sys.argv[2]
if "QUENCHSTATE" in s:
    s = s.replace("QUENCHSTATE", state)
summary = '''## Summary after the second series (2026-11-21)

1. Metastability is shown directly.  Below the front reversal an absorbing droplet in the
   stationary active phase heals when it is smaller than a critical radius and grows when it is
   larger; the critical radius grows from about 300 sites at q = 0.04588 to about 2000 at
   q = 0.04593 and no droplet of any size grows at q = 0.04594 or above.
2. One law, front speed = s (q* - q) - D / R, describes the droplets and the flat fronts, with
   the reversal q* of the fit equal to the zero of the planar front speed (0.04594).
3. Above the reversal the same law, without a new parameter, gives the radius below which a
   patch of active phase inside the absorbing phase dies (mirror test).
4. After a quench the active phase ends by nucleation and growth of droplets in an active phase
   of unchanged density; the nucleation rate follows ln(rate) = c - B / (q* - q), which makes
   the metastable phase last longer than any run for q within about 3e-5 of q*.
5. Unchanged from tests 1-3: xi stays finite (about 51 sites) at q*; the extrapolated divergence
   of chi lies 0.13-0.33% below q*, not the 0.5% of the draft.  The draft was not edited.

'''
if "## Summary after the second series" not in s:
    i = s.index("## Storage")
    s = s[:i] + summary + s[i:]
i = s.index("## Storage")
s = s[:i] + "## Storage\n\n" + storage.strip() + "\n"
p.write_text(s)
