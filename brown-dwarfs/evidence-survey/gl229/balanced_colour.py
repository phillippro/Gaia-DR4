"""Connect the channel-dependent phase fits to the same interaction likelihood.

Import after the base and data-selection variants so their seed indexes are
unchanged. The centre of a colour proposal includes all extra knots. In the
compact marginal tables Kratio denotes Kblue for models with varying contrast.
"""
import sys
import balanced as a
from colours import keys,Spectrum
assert not set(keys).intersection(a.bp.kinds)
a.bp.kinds.extend(keys)
other=a.model
def model(t):
    return a.bp.prep(Spectrum(t)) if t in keys else other(t)
a.model=a.bp.model=model
if __name__=='__main__':
    a.main(sys.argv[1],*map(int,sys.argv[2:7]),sys.argv[7])

