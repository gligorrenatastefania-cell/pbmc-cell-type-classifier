"""SingleR in a process of its own: it hangs when it shares one with scanpy (two thread libraries).

Usage: python run_singler.py FOLDER      reads x.npy, ref.npy, names.json written by predict_all.py; writes labels.json
"""
import json
import sys
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import singler

d = Path(sys.argv[1])
names = json.loads((d / "names.json").read_text())
x, ref = sp.load_npz(d / "x.npz"), np.asfortranarray(np.load(d / "ref.npy"))
built = singler.train_single(ref_data=ref, ref_labels=names["labels"], ref_features=names["genes"], test_features=names["genes"], num_threads=1)
best = []
for i in range(0, x.shape[0], 2000):
    block = np.asfortranarray(x[i:i + 2000].toarray().T.astype(np.float64))
    best += [str(v) for v in singler.classify_single(block, built, num_threads=1).column("best")]
(d / "labels.json").write_text(json.dumps(best))
