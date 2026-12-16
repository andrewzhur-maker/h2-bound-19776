"""Create the k-retargeted trial from Kapila's published H_2 trial (continued/m2_fine.json).

Only two fields change: k, and beta -> beta*log(k)/log(2305), which keeps the coordinate cap T = beta/log k fixed.
Usage:  python make_trial.py BUNDLE K OUT.json
"""
import json, math, sys
from pathlib import Path

bundle, K, out = Path(sys.argv[1]), int(sys.argv[2]), Path(sys.argv[3])
d = json.load(open(bundle/'continued/m2_fine.json'))
assert d['k'] == 2305, 'expected Kapila\'s k=2305 trial'
d['beta'] = d['beta']*math.log(K)/math.log(2305)
d['k'] = K
json.dump(d, open(out, 'w'))
print(json.dumps(dict(stage='trial', k=K, beta=d['beta'], out=str(out))))
