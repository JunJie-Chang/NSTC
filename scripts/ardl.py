"""
ARDL / UECM estimation engine for the Taiwan fossil-fuel-import study.

Why this builds the UECM design matrix itself instead of relying on
``statsmodels.tsa.ardl.UECM`` end to end:

  statsmodels 0.14.6 ``UECMResults`` computes ``resid`` as ``level_endog -
  fitted_difference``, i.e. it subtracts the fit of ``Dy`` from the *undifferenced*
  ``y``. Consequently ``resid``, ``fittedvalues`` and ``scale`` are wrong
  (sqrt(scale) came out as 12.18 against a true residual sd of 0.0588 on the
  main specification), and every residual-based diagnostic built on them is
  meaningless. ``params`` and ``bse`` ARE correct -- verified to 0 and 2.7e-15
  against the hand-built design matrix, see ``selftest()`` below.

So: design matrix and OLS here (full control over residuals and diagnostics),
statsmodels reused only for the PSS bounds-test critical values and for the
standard hypothesis tests applied to our own residuals.

Sign convention, verified in ``selftest()``:
  UECM  Dy_t = c + lam_y*y_{t-1} + sum_i lam_i*x_{i,t-1} + (differences) + fixed
  Long-run equilibrium (Dy = Dx = 0)  =>  beta_i = -lam_i / lam_y
  statsmodels ``ci_params`` reports the cointegrating vector as ``y - beta'x``,
  so ``ci_params[x] == -beta_x``. Reading it at face value flips the sign of the
  paper's headline elasticity -- do not.
"""
from __future__ import annotations

import warnings
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.diagnostic import acorr_ljungbox, het_arch, linear_reset
from statsmodels.stats.outliers_influence import variance_inflation_factor
from statsmodels.tsa.ardl import ARDL, UECM

warnings.filterwarnings('ignore')

LM_LAGS = 12
ALPHA = 0.05


# ----------------------------------------------------------------------------- design
def build_design(y, X, fixed, p, q):
    """Unrestricted ECM design matrix, column order matching statsmodels UECM.

    p : lags of the dependent variable in the ARDL (UECM carries Dy lags 1..p-1)
    q : dict {name: order}; ARDL order k means levels lags 0..k, so the UECM
        carries Dx lags 0..k-1 plus the lagged level x_{t-1}. statsmodels
        requires every order >= 1.
    """
    cols = {'const': pd.Series(1.0, index=y.index)}
    cols[f'{y.name}.L1'] = y.shift(1)
    for c in X.columns:
        cols[f'{c}.L1'] = X[c].shift(1)
    for i in range(1, p):
        cols[f'D.{y.name}.L{i}'] = y.diff().shift(i)
    for c in X.columns:
        for j in range(0, q[c]):
            cols[f'D.{c}.L{j}'] = X[c].diff().shift(j)
    for c in fixed.columns:
        cols[c] = fixed[c]
    design = pd.DataFrame(cols, index=y.index)
    frame = pd.concat([y.diff().rename('_dy'), design], axis=1).dropna()
    return frame['_dy'], frame.drop(columns='_dy')


@dataclass
class UECMFit:
    y_name: str
    x_names: list
    p: int
    q: dict
    ols: object
    dy: pd.Series
    design: pd.DataFrame
    lr: pd.DataFrame = field(default_factory=pd.DataFrame)

    # --- basics -------------------------------------------------------------
    @property
    def params(self):
        return self.ols.params

    @property
    def resid(self):
        return self.ols.resid

    @property
    def nobs(self):
        return int(self.ols.nobs)

    @property
    def aic(self):
        return float(self.ols.aic)

    @property
    def lam_y(self):
        return float(self.ols.params[f'{self.y_name}.L1'])

    @property
    def level_terms(self):
        return [f'{self.y_name}.L1'] + [f'{c}.L1' for c in self.x_names]


def fit_uecm(y, X, fixed, p, q):
    dy, design = build_design(y, X, fixed, p, q)
    ols = sm.OLS(dy, design).fit()
    fit = UECMFit(y.name, list(X.columns), p, dict(q), ols, dy, design)
    fit.lr = long_run(fit)
    return fit


# ------------------------------------------------------------------- long-run effects
def long_run(fit):
    """beta_i = -lam_i / lam_y with delta-method standard errors."""
    b, V = fit.ols.params, fit.ols.cov_params()
    lam_y = fit.lam_y
    iy = list(b.index).index(f'{fit.y_name}.L1')
    rows = []
    for c in fit.x_names:
        name = f'{c}.L1'
        ix = list(b.index).index(name)
        lam_x = b[name]
        beta = -lam_x / lam_y
        g = np.zeros(len(b))
        g[ix] = -1.0 / lam_y            # d beta / d lam_x
        g[iy] = lam_x / lam_y ** 2      # d beta / d lam_y
        se = float(np.sqrt(g @ V.values @ g))
        t = beta / se if se > 0 else np.nan
        rows.append({'var': c, 'beta': beta, 'se': se, 't': t,
                     'p': 2 * (1 - sm.stats.stattools.stats.norm.cdf(abs(t))),
                     'ci_lo': beta - 1.96 * se, 'ci_hi': beta + 1.96 * se})
    return pd.DataFrame(rows).set_index('var')


def bootstrap_long_run(fit, target, nboot=1000, seed=20260730):
    """Percentile CI for beta_target by residual bootstrap.

    The long-run coefficient is a ratio of estimates, so its finite-sample
    distribution is skewed and the delta method can understate the tails.
    """
    rng = np.random.default_rng(seed)
    Z = fit.design.values
    fitted = fit.ols.fittedvalues.values
    e = fit.ols.resid.values - fit.ols.resid.values.mean()
    iy = list(fit.ols.params.index).index(f'{fit.y_name}.L1')
    ix = list(fit.ols.params.index).index(f'{target}.L1')
    ZtZ_inv_Zt = np.linalg.pinv(Z)
    out = np.empty(nboot)
    for b in range(nboot):
        yb = fitted + e[rng.integers(0, len(e), len(e))]
        pb = ZtZ_inv_Zt @ yb
        out[b] = -pb[ix] / pb[iy]
    return {'lo': float(np.percentile(out, 2.5)),
            'hi': float(np.percentile(out, 97.5)),
            'median': float(np.median(out)), 'draws': out}


# ------------------------------------------------------------------------ bounds tests
def bootstrap_param_draws(fit, nboot=1000, seed=20260730):
    """Residual-bootstrap draws of the full UECM parameter vector."""
    rng = np.random.default_rng(seed)
    Z = fit.design.values
    fitted = fit.ols.fittedvalues.values
    e = fit.ols.resid.values - fit.ols.resid.values.mean()
    pinv = np.linalg.pinv(Z)
    draws = np.empty((nboot, Z.shape[1]))
    for b in range(nboot):
        draws[b] = pinv @ (fitted + e[rng.integers(0, len(e), len(e))])
    return pd.DataFrame(draws, columns=fit.ols.params.index)


def bootstrap_multipliers(fit, target, horizon=24, nboot=500, seed=20260730):
    """Cumulative dynamic multiplier paths with bootstrap percentile bands."""
    draws = bootstrap_param_draws(fit, nboot=nboot, seed=seed)
    paths = []
    for _, row in draws.iterrows():
        shadow = UECMFit(fit.y_name, fit.x_names, fit.p, fit.q,
                         _ParamShim(row), fit.dy, fit.design)
        paths.append(dynamic_multipliers(shadow, target, horizon).values)
    P = np.vstack(paths)
    point = dynamic_multipliers(fit, target, horizon)
    return pd.DataFrame({'point': point.values,
                         'lo': np.percentile(P, 2.5, axis=0),
                         'hi': np.percentile(P, 97.5, axis=0)},
                        index=point.index)


class _ParamShim:
    """Minimal stand-in exposing ``.params`` so dynamic_multipliers can be
    evaluated on a bootstrap draw without refitting."""

    def __init__(self, params):
        self.params = params


def bounds(fit, y, X, fixed, case=3, nsim=100000, seed=20260730):
    """PSS bounds test. F statistic computed from our own OLS; critical values
    and p-values reused from statsmodels (they depend only on case, k and nobs).
    """
    k = len(fit.x_names)
    R = np.zeros((k + 1, len(fit.ols.params)))
    for r, name in enumerate(fit.level_terms):
        R[r, list(fit.ols.params.index).index(name)] = 1.0
    f_own = float(fit.ols.f_test(R).fvalue)

    sm_uecm = UECM.from_ardl(ARDL(y, fit.p, X, dict(fit.q), trend='c', fixed=fixed)).fit()
    asym = sm_uecm.bounds_test(case=case, asymptotic=True)
    simd = sm_uecm.bounds_test(case=case, asymptotic=False, nsim=nsim, seed=seed)
    return {'F': f_own, 'F_statsmodels': float(asym.stat),
            'cv_asymptotic': asym.crit_vals, 'cv_simulated': simd.crit_vals,
            'p_lower_sim': float(simd.p_values['lower']),
            'p_upper_sim': float(simd.p_values['upper'])}


def mcnown_protocol(fit):
    """McNown, Sam & Goh (2018) three-test protocol.

    A significant overall F on the lagged levels is not sufficient: degenerate
    cases can produce it. Cointegration requires rejecting all three.
    """
    idx = list(fit.ols.params.index)
    # 1. overall F on all lagged levels
    R = np.zeros((len(fit.level_terms), len(idx)))
    for r, name in enumerate(fit.level_terms):
        R[r, idx.index(name)] = 1.0
    f_all = fit.ols.f_test(R)
    # 2. t on the lagged dependent variable
    t_dv = fit.ols.t_test(f'{fit.y_name}.L1 = 0')
    # 3. F on the lagged independent levels only
    ind = [f'{c}.L1' for c in fit.x_names]
    R2 = np.zeros((len(ind), len(idx)))
    for r, name in enumerate(ind):
        R2[r, idx.index(name)] = 1.0
    f_ind = fit.ols.f_test(R2)
    reject = (float(f_all.pvalue) < ALPHA and float(t_dv.pvalue) < ALPHA
              and float(f_ind.pvalue) < ALPHA)
    return {'F_overall': float(f_all.fvalue), 'F_overall_p': float(f_all.pvalue),
            't_dv': float(np.squeeze(t_dv.tvalue)), 't_dv_p': float(np.squeeze(t_dv.pvalue)),
            'F_ind': float(f_ind.fvalue), 'F_ind_p': float(f_ind.pvalue),
            'cointegrated': bool(reject)}


# -------------------------------------------------------------------------- diagnostics
def diagnostics(fit):
    e = fit.ols.resid
    lb = acorr_ljungbox(e, lags=[LM_LAGS], model_df=0)
    arch = het_arch(e, nlags=LM_LAGS)
    jb = sm.stats.stattools.jarque_bera(e)
    try:
        reset = linear_reset(fit.ols, power=2, test_type='fitted', use_f=True)
        reset_stat, reset_p = float(reset.statistic), float(reset.pvalue)
    except Exception:
        reset_stat, reset_p = np.nan, np.nan
    # VIF auxiliary regressions must include an intercept, otherwise the
    # R-squared of a regression on trending levels is spuriously near 1 and the
    # VIFs come out in the tens of thousands.
    lev = fit.design[['const'] + fit.level_terms]
    vif = {c: float(variance_inflation_factor(lev.values, i))
           for i, c in enumerate(lev.columns) if c != 'const'}
    return {'resid_sd': float(e.std()),
            'LB_stat': float(lb['lb_stat'].iloc[0]), 'LB_p': float(lb['lb_pvalue'].iloc[0]),
            'ARCH_stat': float(arch[0]), 'ARCH_p': float(arch[1]),
            'JB_stat': float(jb[0]), 'JB_p': float(jb[1]),
            'RESET_stat': reset_stat, 'RESET_p': reset_p,
            'R2': float(fit.ols.rsquared), 'R2_adj': float(fit.ols.rsquared_adj),
            'VIF': vif,
            'no_serial_corr': bool(lb['lb_pvalue'].iloc[0] > ALPHA)}


def cusum(fit):
    """Recursive-residual CUSUM and CUSUMSQ with 5% bands (Brown-Durbin-Evans)."""
    Z, yv = fit.design.values, fit.dy.values
    n, k = Z.shape
    rr = []
    for t in range(k, n):
        b = np.linalg.pinv(Z[:t]) @ yv[:t]
        zt = Z[t]
        f = 1.0 + zt @ np.linalg.pinv(Z[:t].T @ Z[:t]) @ zt
        rr.append((yv[t] - zt @ b) / np.sqrt(f))
    rr = np.asarray(rr)
    s = rr.std(ddof=1)
    T = len(rr)
    cs = np.cumsum(rr) / s
    a = 0.948  # 5% for CUSUM
    r = np.arange(1, T + 1)
    band = a * np.sqrt(T) + 2 * a * (r - 0) / np.sqrt(T)
    css = np.cumsum(rr ** 2) / np.sum(rr ** 2)
    c0 = 0.0 + 1.358 / (np.sqrt(T - 1) + 0.12 + 0.11 / np.sqrt(T - 1))
    idx = fit.design.index[k:]
    return pd.DataFrame({'cusum': cs, 'band': band,
                         'cusumsq': css, 'sq_lo': r / T - c0, 'sq_hi': r / T + c0},
                        index=idx), {
        'cusum_stable': bool(np.all(np.abs(cs) < band)),
        'cusumsq_stable': bool(np.all((css > r / T - c0) & (css < r / T + c0)))}


def dynamic_multipliers(fit, target, horizon=24):
    """Cumulative dynamic multiplier of a unit shock in `target` on the level of y.

    Recursion from the UECM: Dy_t = lam_y*y_{t-1} + lam_x*x_{t-1}
                                   + sum_j gamma_j*Dx_{t-j} + sum_i beta_i*Dy_{t-i}
    with x stepping permanently from 0 to 1 at t = 0.
    """
    b = fit.ols.params
    lam_y, lam_x = fit.lam_y, b[f'{target}.L1']
    gam = [b.get(f'D.{target}.L{j}', 0.0) for j in range(0, fit.q[target])]
    phi = [b.get(f'D.{fit.y_name}.L{i}', 0.0) for i in range(1, fit.p)]
    y_path, dy_hist = [0.0], []
    x_lvl = lambda t: 1.0 if t >= 0 else 0.0
    for t in range(horizon + 1):
        dx = [x_lvl(t - j) - x_lvl(t - j - 1) for j in range(0, fit.q[target])]
        dy = lam_y * y_path[-1] + lam_x * x_lvl(t - 1)
        dy += sum(g * d for g, d in zip(gam, dx))
        dy += sum(pi * (dy_hist[-i] if len(dy_hist) >= i else 0.0)
                  for i, pi in enumerate(phi, start=1))
        dy_hist.append(dy)
        y_path.append(y_path[-1] + dy)
    return pd.Series(y_path[1:], index=range(horizon + 1), name=f'cum_mult_{target}')


# ------------------------------------------------------------------- order selection
def grid_select(y, X, fixed, maxlag=2, maxorder=2, require_no_serial=True):
    """AIC order selection restricted to models with clean residuals.

    Returns the lowest-AIC model that passes Ljung-Box(12) at 5%; if none does,
    returns the lowest-AIC model overall with ``clean=False`` recorded so the
    write-up reports the failure instead of hiding it.
    """
    import itertools
    names = list(X.columns)
    cand = []
    for p in range(1, maxlag + 1):
        for combo in itertools.product(range(1, maxorder + 1), repeat=len(names)):
            q = dict(zip(names, combo))
            try:
                fit = fit_uecm(y, X, fixed, p, q)
            except Exception:
                continue
            lb = acorr_ljungbox(fit.ols.resid, lags=[LM_LAGS], model_df=0)
            cand.append({'p': p, 'q': q, 'aic': fit.aic,
                         'LB_p': float(lb['lb_pvalue'].iloc[0]), 'fit': fit})
    cand.sort(key=lambda d: d['aic'])
    if require_no_serial:
        for c in cand:
            if c['LB_p'] > ALPHA:
                return c['fit'], {'p': c['p'], 'q': c['q'], 'aic': c['aic'],
                                  'LB_p': c['LB_p'], 'clean': True,
                                  'n_candidates': len(cand)}
    c = cand[0]
    return c['fit'], {'p': c['p'], 'q': c['q'], 'aic': c['aic'], 'LB_p': c['LB_p'],
                      'clean': False, 'n_candidates': len(cand)}


# ------------------------------------------------------------------------------ selftest
def selftest(y, X, fixed, p=2, q=1):
    """Validate the hand-built design against statsmodels params/bse and the
    documented ci_params sign convention. Raises on mismatch."""
    qd = {c: q for c in X.columns}
    fit = fit_uecm(y, X, fixed, p, qd)
    u = UECM.from_ardl(ARDL(y, p, X, q, trend='c', fixed=fixed)).fit()
    aligned = fit.ols.params.reindex(u.params.index)
    dp = float(np.abs(aligned - u.params).max())
    db = float(np.abs(fit.ols.bse.reindex(u.bse.index) - u.bse).max())
    assert dp < 1e-9, f'params mismatch vs statsmodels: {dp:.3e}'
    assert db < 1e-9, f'bse mismatch vs statsmodels: {db:.3e}'
    sign_err = float(np.abs(fit.lr['beta'] + u.ci_params[fit.x_names]).max())
    assert sign_err < 1e-9, f'ci_params sign convention changed: {sign_err:.3e}'
    return {'params_maxdiff': dp, 'bse_maxdiff': db,
            'ci_sign_maxdiff': sign_err,
            'statsmodels_resid_sd': float(u.resid.std()),
            'own_resid_sd': float(fit.ols.resid.std())}
