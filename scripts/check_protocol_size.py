"""
Monte Carlo check of ardl.mcnown_protocol: how often does it report
cointegration when y is a random walk unrelated to five random-walk regressors?

    python3 scripts/check_protocol_size.py        # about a minute on 8 cores

A correct 5% procedure should do so in at most about 5% of samples. With
ordinary t and F p-values the rate is several times higher.
"""
import os
import sys
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ardl  # noqa: E402

N, K, REPS, NBOOT = 121, 5, 150, 299


def batch(seed):
    rng = np.random.default_rng(seed)
    idx = pd.date_range('2016-01-01', periods=N, freq='MS')
    naive = boot = 0
    for i in range(REPS):
        X = pd.DataFrame(rng.normal(size=(N, K)).cumsum(0), index=idx,
                         columns=[f'x{j}' for j in range(K)])
        y = pd.Series(rng.normal(size=N).cumsum(), index=idx, name='y')
        fit = ardl.fit_uecm(y, X, pd.DataFrame(index=idx), 2, {c: 1 for c in X})
        boot += ardl.mcnown_protocol(fit, nboot=NBOOT, seed=i)['cointegrated']
        lev = [f'{c}.L1' for c in X]
        p = [float(fit.ols.f_test(', '.join(f'{c} = 0' for c in t)).pvalue)
             for t in (['y.L1'] + lev, ['y.L1'], lev)]
        naive += max(p) < ardl.ALPHA
    return naive, boot


if __name__ == '__main__':
    with ProcessPoolExecutor(min(8, os.cpu_count() or 1)) as ex:
        r = np.array(list(ex.map(batch, range(1, 9))))
    total = REPS * len(r)
    print(f'{total} samples, nominal 5%')
    print(f'  ordinary p-values : {r[:, 0].sum() / total:.3f}')
    print(f'  bootstrap protocol: {r[:, 1].sum() / total:.3f}')
