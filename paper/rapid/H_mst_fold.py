"""Experiment H helper: one MST release from the training records of a fold.

Same coarsening, sampling and decoding as A2_mst_anonymeter.py (fit_sample). The privacy noise
cannot be seeded (see A2_mst_anonymeter.py), so repeated runs of H_delta_cv.R agree only up to
random variation. Called from H_delta_cv.R:
  ~/.venvs/rapid-epjds/bin/python -I paper/rapid/H_mst_fold.py IN.csv OUT.csv EPS SEED
"""
import sys, os, importlib.util
import numpy as np, pandas as pd

here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("a2", os.path.join(here, "A2_mst_anonymeter.py"))
a2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(a2)

inp, out, eps, seed = sys.argv[1], sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
train = pd.read_csv(inp)
syn = a2.fit_sample(a2.coarsen(train), eps, len(train), seed)
syn[train.columns].to_csv(out, index=False)
