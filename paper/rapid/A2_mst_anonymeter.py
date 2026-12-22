"""Experiment A, step 2: MST (differentially private) releases + Anonymeter inference risk.

Continuous variables are coarsened with fixed, data-independent bins before MST (the domain is
treated as public); synthetic values are mapped back to bin midpoints. Run with:
  ~/.venvs/rapid-epjds/bin/python -I paper/rapid/A2_mst_anonymeter.py <step> [eps]
step = mst | anonymeter; eps restricts step mst to one privacy level (to run the levels in parallel).

Sampling from the fitted model: smartnoise-synth 1.0.8 draws the records with mbi 1.1.0, whose
default (method="round") fixes the cell counts by rounding and assigns the values of each variable
in record order within the cells of its parent, without shuffling. Variables that the fitted model
treats as conditionally independent are thereby coupled through the record order. iid_sampling()
switches to method="sample", which draws every record independently from the fitted model. The
releases of the first version of this experiment (November 2026) used the default; all results
that involve MST were recomputed in December 2026.

Reproducibility: smartnoise-synth draws the privacy noise of MST with the secure generator of
OpenDP (snsynth.utils.gaussian_noise), which np.random.seed does not control. Two runs with the
same seed therefore give different releases, the more so the smaller epsilon is (about 0.1 % of
the cells differ at epsilon = 1000, about 30 % at epsilon = 1). The releases used in the paper are
archived in results/A_mst_releases.tar.gz. Unpack the archive into data/A/ instead of running step
mst to reproduce Table 4 exactly; a fresh run of step mst gives the same picture, with visibly
different values at epsilon = 0.1, where the releases differ most.
"""
import sys, glob, os, json
import numpy as np, pandas as pd

D = "paper/rapid/data/A"
R = "paper/rapid/results"
BINS = {
    "age": [16, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 91],
    "hours.per.week": [0, 20, 30, 39, 40, 45, 50, 60, 100],
    "capital.gain": [-1, 0, 5000, 10000, 100000],
    "capital.loss": [-1, 0, 1500, 2000, 5000],
}
REP = {"capital.gain": [0, 2500, 7500, 15000], "capital.loss": [0, 750, 1750, 2200]}


def coarsen(df):
    out = df.copy()
    for c, b in BINS.items():
        out[c] = pd.cut(df[c], b, labels=False).astype(str)
    out["education.num"] = df["education.num"].astype(str)
    return out.astype(str)


def decode(df):
    out = df.copy()
    for c, b in BINS.items():
        k = out[c].astype(float).astype(int)
        mids = REP.get(c, [(b[i] + b[i + 1]) / 2 for i in range(len(b) - 1)])
        out[c] = [mids[i] for i in k]
    out["education.num"] = out["education.num"].astype(int)
    return out


EPS = [0.1, 1.0, 10.0, 1000.0]   # 1000: reference with negligible noise


def iid_sampling():
    """Make mbi draw synthetic records independently from the fitted model (see module docstring)."""
    from mbi.markov_random_field import MarkovRandomField as MRF
    if getattr(MRF.synthetic_data, "_iid", False):
        return
    orig = MRF.synthetic_data

    def synthetic_data(self, rows=None, method="sample"):
        return orig(self, rows=rows, method="sample")
    synthetic_data._iid = True
    MRF.synthetic_data = synthetic_data


def fit_sample(tc, eps, n, seed):
    """One MST release with n records from the coarsened data tc."""
    from snsynth import Synthesizer
    iid_sampling()
    np.random.seed(seed)
    s = Synthesizer.create("mst", epsilon=eps, verbose=False)
    s.fit(tc, preprocessor_eps=0.0, categorical_columns=list(tc.columns))
    return decode(s.sample(n)[tc.columns])


def run_mst(only=None):
    train = pd.read_csv(f"{D}/train.csv")
    tc = coarsen(train)
    for eps in ([float(only)] if only else EPS):
        for i in range(1, 6):
            syn = fit_sample(tc, eps, len(train), 4000 + i)
            syn.to_csv(f"{D}/syn_mst{eps:g}_{i}.csv", index=False)
            print("mst", eps, i, flush=True)


def run_anonymeter(only=None):
    """Inference risk with every training record attacked once (held-out half as control set)."""
    from anonymeter.evaluators import InferenceEvaluator
    train = pd.read_csv(f"{D}/train.csv"); hold = pd.read_csv(f"{D}/holdout.csv")
    aux = [c for c in train.columns if c != "income"]
    rows = []
    for f in sorted(glob.glob(f"{D}/syn_*.csv")):
        syn = pd.read_csv(f)[train.columns]
        ev = InferenceEvaluator(ori=train, syn=syn, control=hold, aux_cols=aux,
                                secret="income", n_attacks=min(len(train), len(hold)))
        ev.evaluate(n_jobs=int(os.environ.get("CORES", "-1")))
        r = ev.risk(confidence_level=0.95); z = ev.results(confidence_level=0.95)
        name = os.path.basename(f)[4:-4]
        rows.append({"release": name, "anon_risk": r.value, "anon_lo": r.ci[0], "anon_hi": r.ci[1],
                     "anon_attack": z.attack_rate.value, "anon_control": z.control_rate.value,
                     "anon_naive": z.baseline_rate.value})
        print(rows[-1], flush=True)
    pd.DataFrame(rows).to_csv(f"{R}/A_anonymeter.csv", index=False)


if __name__ == "__main__":
    {"mst": run_mst, "anonymeter": run_anonymeter}[sys.argv[1]](*sys.argv[2:3])
