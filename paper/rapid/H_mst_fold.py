"""Experiment H helper: one MST release from the training records of a fold.

Same coarsening and decoding as A2_mst_anonymeter.py. Called from H_delta_cv.R:
  ~/.venvs/rapid-epjds/bin/python -I paper/rapid/H_mst_fold.py IN.csv OUT.csv EPS SEED
"""
import sys, os, importlib.util
import numpy as np, pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("a2", os.path.join(here, "A2_mst_anonymeter.py"))
a2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(a2)

inp, out, eps, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
from snsynth import Synthesizer
train = pd.read_csv(inp)
tc = a2.coarsen(train)
np.random.seed(seed)
s = Synthesizer.create("mst", epsilon=eps, verbose=False)
s.fit(tc, preprocessor_eps=0.0, categorical_columns=list(tc.columns))
syn = a2.decode(s.sample(len(train))[tc.columns])
syn[train.columns].to_csv(out, index=False)
