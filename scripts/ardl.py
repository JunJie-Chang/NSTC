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


def _boot_resid(ols):
    """Centred OLS residuals inflated by sqrt(n / (n - k)).

    OLS residuals have variance sigma^2 (n - k) / n on average. Resampling them
    raw understates the error variance; with k = 25 and n = 119 that makes every
    bootstrap interval about 11% too narrow.
    """
    e = np.asarray(ols.resid, dtype=float)
    return (e - e.mean()) * np.sqrt(ols.nobs / ols.df_resid)


def bootstrap_long_run(fit, target, nboot=1000, seed=20260730):
    """Percentile CI for beta_target by residual bootstrap.

    The long-run coefficient is a ratio of estimates, so its finite-sample
    distribution need not be symmetric. Residuals are rescaled for degrees of
    freedom, see ``_boot_resid``.
    """
    rng = np.random.default_rng(seed)
    Z = fit.design.values
    fitted = fit.ols.fittedvalues.values
    e = _boot_resid(fit.ols)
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
    e = _boot_resid(fit.ols)
    pinv = np.linalg.pinv(Z)
    draws = np.empty((nboot, Z.shape[1]))
    for b in range(nboot):
        draws[b] = pinv @ (fitted + e[rng.integers(0, len(e), len(e))])
    return pd.DataFrame(draws, columns=fit.ols.params.index)


def bootstrap_long_run_all(fit, nboot=2000, seed=20260730):
    """95% percentile intervals for every long-run coefficient.

    Uses the draws of ``bootstrap_long_run``, so the intervals agree with it.
    """
    d = bootstrap_param_draws(fit, nboot=nboot, seed=seed)
    b = pd.DataFrame({c: -d[f'{c}.L1'] / d[f'{fit.y_name}.L1'] for c in fit.lr.index})
    return pd.DataFrame({'lo': b.quantile(0.025), 'hi': b.quantile(0.975)})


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


def _rss(dy, W, V):
    """Residual sums of squares of dy on [W, V], one regression per draw.

    dy : (B, n);  W : (n, m) regressors common to all draws;  V : (B, n, r)
    regressors that differ by draw (lags of the simulated y). W is partialled
    out once (Frisch-Waugh-Lovell), leaving an r x r solve per draw. Also
    returns the coefficients and inverse cross-products on V.
    """
    Q, _ = np.linalg.qr(W)
    ry = dy - (dy @ Q) @ Q.T
    if V.shape[2] == 0:
        return (ry ** 2).sum(1), None, None
    rV = V - np.einsum('nk,bkr->bnr', Q, np.einsum('nk,bnr->bkr', Q, V))
    A = np.linalg.inv(np.einsum('bnr,bns->brs', rV, rV))
    g = np.einsum('brs,bs->br', A, np.einsum('bnr,bn->br', rV, ry))
    e = ry - np.einsum('bnr,br->bn', rV, g)
    return (e ** 2).sum(1), g, A


def _protocol_stats(dy, Y, fixed_part, lev_x, p):
    """F_overall, t_dv, F_ind for a batch of draws.

    Y : (B, n, p) holding y_{t-1}, Dy_{t-1}, ..., Dy_{t-p+1}.
    """
    n = dy.shape[1]
    W_full = np.column_stack([fixed_part, lev_x])
    kx = lev_x.shape[1]
    dof = n - W_full.shape[1] - p
    rss, g, A = _rss(dy, W_full, Y)
    s2 = rss / dof
    t_dv = g[:, 0] / np.sqrt(s2 * A[:, 0, 0])
    rss_all, _, _ = _rss(dy, fixed_part, Y[:, :, 1:])
    rss_ind, _, _ = _rss(dy, fixed_part, Y)
    return ((rss_all - rss) / (kx + 1) / s2, t_dv, (rss_ind - rss) / kx / s2)


def mcnown_protocol(fit, nboot=2000, seed=20260730):
    """Three-test cointegration protocol of McNown, Sam & Goh (2018).

    A significant overall F on the lagged levels is not sufficient: degenerate
    cases can produce it. Cointegration requires rejecting all three of
      F_overall  all lagged levels zero,
      t_dv       lagged dependent level zero (one-sided, negative),
      F_ind      lagged independent levels zero.

    None of these has its textbook t or F distribution when the levels are
    I(1), so ordinary p-values over-reject. Each p-value here comes from a
    recursive residual bootstrap that imposes the null of that test. The
    regressors are held at their observed values (a conditional variant of the
    paper's scheme, which also resamples the regressors).
    """
    names = list(fit.design.columns)
    Z, dy = fit.design.values, fit.dy.values
    n, p = len(dy), fit.p
    ylags = [f'{fit.y_name}.L1'] + [f'D.{fit.y_name}.L{i}' for i in range(1, p)]
    lev_names = [f'{c}.L1' for c in fit.x_names]
    iy = [names.index(c) for c in ylags]
    ix = [names.index(c) for c in lev_names]
    # columns that are identically zero carry nothing and break the QR step
    ifx = [i for i, c in enumerate(names)
           if i not in iy and i not in ix and np.any(Z[:, i] != 0)]
    fixed_part, lev_x = Z[:, ifx], Z[:, ix]
    obs = [float(v[0]) for v in _protocol_stats(
        dy[None, :], Z[:, iy][None, :, :], fixed_part, lev_x, p)]

    rng = np.random.default_rng(seed)
    drop = {'F_overall': [iy[0]] + ix, 't_dv': [iy[0]], 'F_ind': ix}
    pvals = {}
    for j, (test, zero) in enumerate(drop.items()):
        keep = [i for i in range(len(names)) if i not in zero]
        r = sm.OLS(dy, Z[:, keep]).fit()
        b = np.zeros(len(names))
        b[keep] = r.params
        e = _boot_resid(r)[rng.integers(0, n, (nboot, n))]
        det = Z[:, [i for i in range(len(names)) if i not in iy]] @ \
            b[[i for i in range(len(names)) if i not in iy]]
        Y = np.empty((nboot, n, p))
        D = np.empty((nboot, n))
        state = np.tile(Z[0, iy], (nboot, 1))
        for t in range(n):
            Y[:, t, :] = state
            D[:, t] = det[t] + state @ b[iy] + e[:, t]
            new = state.copy()
            new[:, 0] = state[:, 0] + D[:, t]
            if p > 1:
                new[:, 1] = D[:, t]
                new[:, 2:] = state[:, 1:-1]
            state = new
        sim = _protocol_stats(D, Y, fixed_part, lev_x, p)[j]
        hits = (sim <= obs[j]) if test == 't_dv' else (sim >= obs[j])
        pvals[test] = float((1 + hits.sum()) / (nboot + 1))
    return {'F_overall': obs[0], 'F_overall_p': pvals['F_overall'],
            't_dv': obs[1], 't_dv_p': pvals['t_dv'],
            'F_ind': obs[2], 'F_ind_p': pvals['F_ind'],
            'nboot': nboot,
            'cointegrated': bool(max(pvals.values()) < ALPHA)}


def ar_root_modulus(fit):
    """Largest modulus of the autoregressive roots of the levels representation.

    |1 + lam_y| < 1 is the stability condition only when p = 1.
    """
    b = fit.ols.params
    phi = [float(b.get(f'D.{fit.y_name}.L{i}', 0.0)) for i in range(1, fit.p)]
    a = np.zeros(fit.p)              # y_t = a_1 y_{t-1} + ... + a_p y_{t-p}
    a[0] = 1.0 + fit.lam_y
    for i, f in enumerate(phi, start=1):
        a[i - 1] += f
        a[i] -= f
    return float(np.abs(np.roots(np.r_[1.0, -a])).max())


def coef_difference(fit, a, b, wa=1.0, wb=1.0):
    """Delta-method test of wa * beta_a = wb * beta_b."""
    par, V = fit.ols.params, fit.ols.cov_params()
    ly = fit.lam_y
    d = -(wa * par[f'{a}.L1'] - wb * par[f'{b}.L1']) / ly
    g = pd.Series(0.0, index=par.index)
    g[f'{a}.L1'], g[f'{b}.L1'] = -wa / ly, wb / ly
    g[f'{fit.y_name}.L1'] = -d / ly
    se = float(np.sqrt(g @ V @ g))
    return {'diff': float(d), 'se': se,
            'p': float(2 * (1 - sm.stats.stattools.stats.norm.cdf(abs(d / se))))}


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


def cusumsq_c0(T):
    """5% two-sided CUSUMSQ band half-width, Edgerton & Wells (1994).

    Same approximation and constants as statsmodels' RecursiveLS. The effective
    sample is T/2 - 1, not T: using T gives a band roughly sqrt(2) too narrow.
    """
    m = 0.5 * T - 1
    return 1.3581015 / m ** 0.5 - 0.6701218 / m - 0.8858694 / m ** 1.5


def cusum(fit):
    """Recursive-residual CUSUM and CUSUMSQ with 5% bands (Brown-Durbin-Evans).

    A one-step forecast error exists only when z_t lies in the row space of the
    earlier rows. The first observation of a new dummy (the break) does not, so
    it is skipped rather than given an arbitrary minimum-norm forecast.
    """
    Z, yv = fit.design.values, fit.dy.values
    scale = np.abs(Z).max(axis=0)
    Z = Z / np.where(scale > 0, scale, 1.0)
    n, k = Z.shape
    rr, idx = [], []
    for t in range(1, n):
        pinv = np.linalg.pinv(Z[:t], rcond=1e-10)
        zt = Z[t]
        proj = zt @ pinv                       # weights on the earlier rows
        if np.abs(proj @ Z[:t] - zt).max() > 1e-6:
            continue
        rr.append((yv[t] - proj @ yv[:t]) / np.sqrt(1.0 + proj @ proj))
        idx.append(fit.design.index[t])
    rr = np.asarray(rr)
    s = rr.std(ddof=1)
    T = len(rr)
    cs = np.cumsum(rr) / s
    a = 0.948  # 5% for CUSUM
    r = np.arange(1, T + 1)
    band = a * np.sqrt(T) + 2 * a * r / np.sqrt(T)
    css = np.cumsum(rr ** 2) / np.sum(rr ** 2)
    c0 = cusumsq_c0(T)
    return pd.DataFrame({'cusum': cs, 'band': band,
                         'cusumsq': css, 'sq_lo': r / T - c0, 'sq_hi': r / T + c0},
                        index=pd.Index(idx, name=fit.design.index.name)), {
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

    AIC is compared on one common estimation window. Lower-order models lose
    fewer initial observations, and AIC values from different samples are not
    comparable. The chosen order is then re-estimated on all usable rows.

    Returns the lowest-AIC model that passes Ljung-Box(12) at 5%; if none does,
    returns the lowest-AIC model overall with ``clean=False`` recorded so the
    write-up reports the failure instead of hiding it.
    """
    import itertools
    names = list(X.columns)
    cand = []
    start = build_design(y, X, fixed, maxlag,
                         {c: maxorder for c in names})[0].index[0]
    for p in range(1, maxlag + 1):
        for combo in itertools.product(range(1, maxorder + 1), repeat=len(names)):
            q = dict(zip(names, combo))
            try:
                fit = fit_uecm(y, X, fixed, p, q)
            except Exception:
                continue
            lb = acorr_ljungbox(fit.ols.resid, lags=[LM_LAGS], model_df=0)
            aic = float(sm.OLS(fit.dy.loc[start:], fit.design.loc[start:]).fit().aic)
            cand.append({'p': p, 'q': q, 'aic': aic,
                         'LB_p': float(lb['lb_pvalue'].iloc[0]), 'fit': fit})
    cand.sort(key=lambda d: d['aic'])
    clean = [c for c in cand if c['LB_p'] > ALPHA]
    if require_no_serial:
        for c in cand:
            if c['LB_p'] > ALPHA:
                return c['fit'], {'p': c['p'], 'q': c['q'], 'aic': c['aic'],
                                  'LB_p': c['LB_p'], 'clean': True,
                                  'clean_candidates': clean,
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
