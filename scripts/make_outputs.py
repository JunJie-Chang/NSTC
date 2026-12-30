"""
Build the paper deliverables from output/results/: LaTeX tables (booktabs) and
publication figures (PNG, 300 dpi).

    python3 scripts/run_specs.py && python3 scripts/make_outputs.py

Requires \\usepackage{booktabs} and \\usepackage{threeparttable} in the paper
preamble.

Figures are PNG at 300 dpi, built with seaborn on a validated categorical palette (see SERIES
below). Identity is never carried by colour alone: every chart with two or more
series has a legend, and the stacked area additionally carries direct labels
because two of its four hues fall below 3:1 contrast on white.
"""
import json
import os
import shutil
import sys
import warnings

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ardl          # noqa: E402
import run_specs as R  # noqa: E402

warnings.filterwarnings('ignore')

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RES = os.path.join(ROOT, 'output', 'results')
TAB = os.path.join(ROOT, 'output', 'tables')
FIG = os.path.join(ROOT, 'output', 'figures')
for d in (TAB, FIG):
    os.makedirs(d, exist_ok=True)

import seaborn as sns

# Categorical slots 1-4 of the validated reference palette, in the documented
# order (the ordering is the CVD-safety mechanism -- do not reshuffle).
# Validated for the stacked-area adjacent pairlist on a white print surface:
#   node scripts/validate_palette.js "#2a78d6,#eb6834,#1baf7a,#eda100" \
#        --mode light --surface "#ffffff"
#   lightness band PASS | chroma PASS | CVD worst adjacent dE 9.1 PASS
#   normal-vision worst adjacent dE 22.9 PASS | contrast WARN on aqua+yellow
# The contrast WARN triggers the relief rule, so the stacked area carries direct
# labels in addition to its legend (see f3_re_mix).
SERIES = ['#2a78d6', '#eb6834', '#1baf7a', '#eda100']
# Blue sequential steps, used when two marks describe the SAME entity
# (raw series vs its annual mean) -- same hue, different step, never two hues.
BLUE = {'light': '#9ec5f4', 'mid': '#2a78d6', 'dark': '#1c5cab', 'wash': '#cde2fb'}
INK = {'primary': '#0b0b0b', 'secondary': '#52514e', 'muted': '#898781',
       'grid': '#e1e0d9', 'axis': '#c3c2b7'}

# Print figures render on one surface (paper white), so there is no dark-mode
# variant here, and a static PDF has no hover layer.
sns.set_theme(style='whitegrid', context='paper', palette=SERIES, rc={
    'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9.5,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
    'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'axes.edgecolor': INK['axis'], 'axes.linewidth': 0.7,
    'grid.color': INK['grid'], 'grid.linewidth': 0.6,
    'text.color': INK['primary'], 'axes.labelcolor': INK['secondary'],
    'xtick.color': INK['muted'], 'ytick.color': INK['muted'],
    'axes.spines.top': False, 'axes.spines.right': False,
    'figure.dpi': 150, 'savefig.bbox': 'tight', 'savefig.facecolor': 'white',
})


def legend(ax, **kw):
    """Legend in ink tokens; the colored handle beside the text carries identity."""
    lg = ax.legend(frameon=False, **kw)
    for txt in lg.get_texts():
        txt.set_color(INK['secondary'])
    return lg

PRETTY = {'lnRE': r'$\ln RE$', 'lnRE_disp': r'$\ln RE^{disp}$',
          'lnRE_var': r'$\ln RE^{var}$', 'lnEC': r'$\ln EC$',
          'nucsh': r'$NUC^{share}$', 'lnER': r'$\ln ER$', 'lnPF': r'$\ln PF$',
          'lnP_coal': r'$\ln P^{coal}$', 'lnP_lng': r'$\ln P^{LNG}$',
          'lnFFI_power': r'$\ln FFI^{power}$', 'lnFFI_all': r'$\ln FFI^{all}$',
          'lnEC ': r'$\ln EC$', 'nuc_share': r'$NUC^{share}$'}


def stars(p):
    return '***' if p < 0.01 else '**' if p < 0.05 else '*' if p < 0.10 else ''


def fmt(v, d=3):
    return '' if v is None or (isinstance(v, float) and not np.isfinite(v)) else f'{v:.{d}f}'


def tex(s):
    """Escape free text for LaTeX text mode.

    Spec labels carry variable names like FFI_power and nuc_share; an unescaped
    underscore is a subscript command outside maths and aborts the compile.
    """
    for a, b in (('\\', r'\textbackslash{}'), ('&', r'\&'), ('%', r'\%'),
                 ('#', r'\#'), ('_', r'\_'), ('$', r'\$')):
        s = s.replace(a, b)
    return s


def write(name, body):
    """Write a table, wrapping notes in threeparttable.

    ``\\begin{tablenotes}`` is only legal inside a ``threeparttable``
    environment; emitting it directly under ``table`` is a compile error.
    """
    if r'\begin{tablenotes}' in body:
        body = body.replace(r'\begin{tabular}',
                            '\\begin{threeparttable}\n\\begin{tabular}', 1)
        body = body.replace(r'\end{tablenotes}',
                            '\\end{tablenotes}\n\\end{threeparttable}', 1)
    path = os.path.join(TAB, name)
    with open(path, 'w') as f:
        f.write(body)
    print('  ', path)


def savefig(fig, name):
    path = os.path.join(FIG, f'{name}.png')
    fig.savefig(path, dpi=300)      # 300 dpi so it holds up in print
    plt.close(fig)
    print('  ', path)


# ============================================================================ tables
def t1_descriptive(panel):
    rows = []
    defs = [('lnFFI_power', np.log(panel.ffi_pwr_TJ), 'ln TJ'),
            ('lnFFI_all', np.log(panel.ffi_all_TJ), 'ln TJ'),
            ('lnRE', np.log(panel.re_mwh), 'ln MWh'),
            ('lnRE_disp', np.log(panel.re_disp), 'ln MWh'),
            ('lnRE_var', np.log(panel.re_var.replace(0, np.nan)), 'ln MWh'),
            ('lnEC', np.log(panel.ec_mwh), 'ln MWh'),
            ('nuc_share', panel.nuc_share, 'ratio'),
            ('lnER', np.log(panel.usd_twd), 'ln NTD/USD'),
            ('lnPF', np.log(panel.pf_index), 'ln index'),
            ('lnP_coal', np.log(panel.p_coal), 'ln USD/mt'),
            ('lnP_lng', np.log(panel.p_lng), 'ln USD/mmbtu')]
    for name, s, unit in defs:
        f, t = s.dropna(), s.loc[R.TRANS_START:].dropna()
        rows.append([PRETTY.get(name, name), unit,
                     fmt(f.mean()), fmt(f.std()), fmt(f.min()), fmt(f.max()), str(len(f)),
                     fmt(t.mean()), fmt(t.std()), str(len(t))])
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Descriptive statistics}', r'\label{tab:descriptive}',
            r'\footnotesize', r'\setlength{\tabcolsep}{4pt}',
            r'\begin{tabular}{@{}llrrrrrrrr@{}}', r'\toprule',
            r'& & \multicolumn{5}{c}{Full sample}'
            r' & \multicolumn{3}{c}{Transition sample} \\',
            r'\cmidrule(lr){3-7}\cmidrule(lr){8-10}',
            r'Variable & Unit & Mean & SD & Min & Max & $N$ & Mean & SD & $N$ \\',
            r'\midrule']
    body += [' & '.join(r) + r' \\' for r in rows]
    body += [r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item Full sample 2000:01--2026:01; transition sample '
             r'2016:01--2026:01. $\ln RE^{var}$ is undefined for eleven months of '
             r'2000 in which solar and wind output was zero, hence $N=302$ in the '
             r'full sample.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T1_descriptive.tex', '\n'.join(body))


def t2_unitroot():
    ur = pd.read_csv(os.path.join(RES, 'unit_root.csv'))
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Unit root tests}', r'\label{tab:unitroot}', r'\small',
            r'\begin{tabular}{lrrrrrrl}', r'\toprule',
            r'& \multicolumn{3}{c}{Level} & \multicolumn{2}{c}{First difference}'
            r' & \multicolumn{2}{c}{Zivot--Andrews} \\',
            r'\cmidrule(lr){2-4}\cmidrule(lr){5-6}\cmidrule(lr){7-8}',
            r'Variable & ADF & ADF$^{sa}$ & KPSS & ADF & KPSS & $p$ & Break \\', r'\midrule']
    for sample, title in [('transition', 'Panel A: Transition sample (2016:01--2026:01)'),
                          ('full', 'Panel B: Full sample (2000:01--2026:01)')]:
        body.append(r'\multicolumn{8}{l}{\textit{' + title + r'}} \\')
        for _, r in ur[ur['sample'] == sample].iterrows():
            body.append(' & '.join([
                PRETTY.get(r['var'], r['var']),
                fmt(r.adf_level_p), fmt(r.adf_sa_p), fmt(r.kpss_level_p),
                fmt(r.adf_diff_p), fmt(r.kpss_diff_p),
                fmt(r.za_p), str(r.za_break).replace('-', ':')]) + r' \\')
        if sample == 'transition':
            body.append(r'\addlinespace')
    body += [r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item Entries are $p$-values. ADF includes a constant and trend in '
             r'levels, a constant in differences; $H_0$: unit root. ADF$^{sa}$ repeats the '
             r'levels test after removing monthly means. KPSS $H_0$: '
             r'stationarity. Zivot--Andrews allows one endogenous break; $H_0$: unit '
             r'root with break. KPSS $p$-values are bounded at 0.01 and 0.10 by the '
             r'lookup table.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T2_unitroot.tex', '\n'.join(body))


def t3_bounds(S):
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Cointegration: bounds test and the McNown et al. (2018) protocol}',
            r'\label{tab:bounds}', r'\small', r'\begin{tabular}{lrrrrrl}', r'\toprule',
            r'Spec. & $F_{overall}$ & $t_{DV}$ & $F_{ind}$ & \multicolumn{2}{c}{Simulated CV (99\%)}'
            r' & Cointegrated \\',
            r'\cmidrule(lr){5-6}', r' & & & & Lower & Upper & \\', r'\midrule']
    for k, v in S.items():
        if k not in R.SPECS:
            continue
        m, b = v['mcnown'], v['bounds']
        body.append(' & '.join([
            k, f"{b['F']:.3f}{stars(m['F_overall_p'])}",
            f"{m['t_dv']:.3f}{stars(m['t_dv_p'])}",
            f"{m['F_ind']:.3f}{stars(m['F_ind_p'])}",
            fmt(b['cv_sim_99'][0]), fmt(b['cv_sim_99'][1]),
            'Yes' if m['cointegrated'] else 'No']) + r' \\')
    body += [r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item $F_{overall}$ tests $H_0:\lambda_1=\cdots=\lambda_{k+1}=0$ on the '
             r'lagged levels. Cointegration additionally requires rejecting $H_0:'
             r'\lambda_{y}=0$ ($t_{DV}$) and $H_0$: lagged independent levels jointly '
             r'zero ($F_{ind}$), which rules out the degenerate cases. Stars are based on '
             r'recursive-bootstrap $p$-values with the null of each test imposed (2{,}000 '
             r'replications), not on the standard $t$ and $F$ distributions. The bounds are '
             r'simulated at the actual sample size (100{,}000 replications) and do not '
             r'allow for the seasonal and break dummies. $^{*}p<0.10$, $^{**}p<0.05$, '
             r'$^{***}p<0.01$.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T3_bounds.tex', '\n'.join(body))


def t4_longrun(S):
    order = ['lnRE', 'lnRE_disp', 'lnRE_var', 'lnEC', 'nucsh', 'lnER', 'lnPF',
             'lnP_coal', 'lnP_lng']
    cols = ['M1', 'M8', 'M2', 'M3', 'M4', 'M5']
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Long-run coefficients}', r'\label{tab:longrun}',
            r'\footnotesize',
            r'\setlength{\tabcolsep}{2.2pt}',
            r'\begin{tabular}{@{}l' + 'r' * len(cols) + r'@{}}', r'\toprule',
            'Variable & ' + ' & '.join(cols) + r' \\', r'\midrule']
    for var in order:
        if not any(var in S[c]['long_run'] for c in cols):
            continue
        est, se = [], []
        for c in cols:
            lr = S[c]['long_run']
            if var in lr:
                est.append(f"{lr[var]['beta']:.4f}{stars(lr[var]['p'])}")
                se.append(f"({lr[var]['se']:.4f})")
            else:
                est.append('')
                se.append('')
        body.append(f'{PRETTY.get(var, var)} & ' + ' & '.join(est) + r' \\')
        body.append(' & ' + ' & '.join(se) + r' \\')
    body.append(r'\addlinespace')
    body.append(r'$\lambda_{y}$ (ECM speed) & ' +
                ' & '.join(f"{S[c]['lam_y']:.3f}" for c in cols) + r' \\')
    body.append(r'$\eta_{RE}$ bootstrap CI & ' +
                ' & '.join(f"[{S[c]['eta_re_ci_boot'][0]:.3f},{S[c]['eta_re_ci_boot'][1]:.3f}]"
                           for c in cols) + r' \\')
    body.append(r'\midrule')
    body.append('Observations & ' + ' & '.join(str(S[c]['nobs']) for c in cols) + r' \\')
    body.append('Parameters & ' + ' & '.join(str(S[c]['n_params']) for c in cols) + r' \\')
    body.append(r'Adj. $R^2$ & ' +
                ' & '.join(fmt(S[c]['diagnostics']['R2_adj']) for c in cols) + r' \\')
    body += [r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item Long-run coefficients $\beta_i=-\lambda_i/\lambda_y$ from the '
             r'unrestricted ECM, delta-method standard errors in parentheses. '
             r'$\eta_{RE}$ is the coefficient on the renewable term (variable renewables in '
             r'M4). M1 main; M8 adds a linear trend; M2 $FFI^{all}$; M3 full sample; M4 renewables split into dispatchable '
             r'and variable; M5 drops $NUC^{share}$. All specifications include '
             r'centred seasonal dummies and a 2022:11 break dummy. '
             r'$^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T4_longrun.tex', '\n'.join(body))


#: design-matrix column name -> the notation used in the paper
TERM_MATH = {'lnFFI': r'\ln FFI', 'lnRE': r'\ln RE', 'lnRE_disp': r'\ln RE^{disp}',
             'lnRE_var': r'\ln RE^{var}', 'lnEC': r'\ln EC',
             'nucsh': r'NUC^{share}', 'lnER': r'\ln ER', 'lnPF': r'\ln PF',
             'lnP_coal': r'\ln P^{coal}', 'lnP_lng': r'\ln P^{LNG}'}


def term_label(name):
    """Render a UECM design-matrix column name in the paper's notation.

    Without this the table would print code identifiers such as ``D.lnRE.L0``
    and ``D_break``, which do not match the notation used in the text.
    """
    if name == 'const':
        return 'Constant'
    if name == 'D_break':
        return r'$B_t$ (2022:11 break)'
    if name == 'trend':
        return 'Trend'
    diff = name.startswith('D.')
    core = name[2:] if diff else name
    var, _, lag = core.partition('.L')
    sym = TERM_MATH.get(var, var.replace('_', r'\_'))
    sub = 't' if lag in ('', '0') else f't-{lag}'
    return f'${"\\Delta " if diff else ""}{sym}_{{{sub}}}$'


def t5_shortrun():
    sr = pd.read_csv(os.path.join(RES, 'M1_shortrun.csv'), index_col=0)
    keep = [i for i in sr.index if i.startswith('D.') or i.endswith('.L1')
            or i in ('const', 'D_break')]
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Short-run dynamics and error correction (specification M1)}',
            r'\label{tab:shortrun}', r'\small', r'\begin{tabular}{lrrr}', r'\toprule',
            r'Term & Coefficient & Std. error & $p$ \\', r'\midrule']
    for grp, title in [(lambda i: i.endswith('.L1') and not i.startswith('D.'),
                        'Panel A: Lagged levels (error-correction block)'),
                       (lambda i: i.startswith('D.'),
                        'Panel B: Short-run differences'),
                       (lambda i: i in ('const', 'D_break'),
                        'Panel C: Deterministic terms')]:
        body.append(r'\multicolumn{4}{l}{\textit{' + title + r'}} \\')
        for i in keep:
            if not grp(i):
                continue
            r = sr.loc[i]
            body.append(f'{term_label(i)} & {r.coef:.4f}{stars(r.p)} & '
                        f'({r.se:.4f}) & {r.p:.3f}' + r' \\')
        body.append(r'\addlinespace')
    body += [r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item Dependent variable $\Delta\ln FFI^{power}_t$. Seasonal dummies '
             r'estimated but not reported. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T5_shortrun.tex', '\n'.join(body))


def t6_diagnostics(S):
    tests = [('LB_p', r'Ljung--Box(12)'), ('ARCH_p', r'ARCH(12)'),
             ('JB_p', r'Jarque--Bera'), ('RESET_p', r'RESET'),
             ('R2_adj', r'Adj. $R^2$'), ('resid_sd', r'Resid. SD')]
    cols = [k for k in S if k in R.SPECS]
    # 10 columns: footnotesize plus tight column separation to stay inside the
    # text block at a4/2.5cm margins.
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Diagnostic tests and stability}', r'\label{tab:diagnostics}',
            r'\footnotesize', r'\setlength{\tabcolsep}{4pt}',
            r'\begin{tabular}{@{}l' + 'r' * len(cols) + r'@{}}', r'\toprule',
            'Test & ' + ' & '.join(cols) + r' \\', r'\midrule']
    for key, label in tests:
        body.append(f'{label} & ' +
                    ' & '.join(fmt(S[c]['diagnostics'][key]) for c in cols) + r' \\')
    body.append(r'Max VIF & ' + ' & '.join(fmt(S[c]['vif_max'], 2) for c in cols) + r' \\')
    body.append('CUSUM stable & ' +
                ' & '.join('Yes' if S[c]['stability']['cusum_stable'] else 'No'
                           for c in cols) + r' \\')
    body.append('CUSUMSQ stable & ' +
                ' & '.join('Yes' if S[c]['stability']['cusumsq_stable'] else 'No'
                           for c in cols) + r' \\')
    body.append('AR root modulus & ' +
                ' & '.join(fmt(S[c]['ar_root_modulus'], 2) for c in cols) + r' \\')
    body += [r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item Entries for the four tests are $p$-values; values above 0.05 mean '
             r'the null of no serial correlation, no ARCH, normality and correct '
             r'functional form is not rejected. VIF is computed on the lagged level '
             r'terms. Stability from recursive-residual CUSUM and CUSUMSQ at the 5\% '
             r'level (CUSUMSQ band: Edgerton and Wells, 1994). An AR root modulus below one '
             r'means the adjustment is dynamically stable.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T6_diagnostics.tex', '\n'.join(body))


def t7_robustness(S):
    # The variation column holds sentence-length text, so it needs a fixed-width
    # paragraph column rather than an l column that would overrun the margin.
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Robustness of the long-run renewable elasticity $\eta_{RE}$}',
            r'\label{tab:robustness}', r'\small',
            r'\setlength{\tabcolsep}{5pt}',
            r'\begin{tabular}{@{}l p{5.4cm} r r r l@{}}', r'\toprule',
            r'Spec. & Variation & $\eta_{RE}$ & Std. err. & $p$ & Bootstrap 95\% CI \\',
            r'\midrule']
    for k, v in S.items():
        if k not in R.SPECS:
            continue
        body.append(' & '.join([
            k, tex(v['label']),
            f"{v['eta_re']:.4f}{stars(v['eta_re_p'])}",
            fmt(v['eta_re_se'], 4), fmt(v['eta_re_p'], 3),
            f"[{v['eta_re_ci_boot'][0]:.3f}, {v['eta_re_ci_boot'][1]:.3f}]"]) + r' \\')
        if 'split' in v:
            d, ci = v['long_run']['lnRE_disp'], v['split']['disp_ci_boot']
            body.append(' & '.join([
                '', r'\quad dispatchable term', f"{d['beta']:.4f}{stars(d['p'])}",
                fmt(d['se'], 4), fmt(d['p'], 3), f'[{ci[0]:.3f}, {ci[1]:.3f}]']) + r' \\')
    m10 = S['M10']
    body += [r'\midrule',
             r'\multicolumn{6}{@{}l}{\textit{M10: rolling $\eta_{RE}$, '
             f"{m10['window']}" r'-month window}} \\',
             f"\\multicolumn{{6}}{{@{{}}l}}{{{m10['n_windows']} windows; "
             f"$\\eta_{{RE}}$ ranges {m10['beta_min']:.4f} to {m10['beta_max']:.4f}, "
             f"ending at {m10['beta_last']:.4f}}} \\\\",
             r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item The M4 row is the coefficient on $\ln RE^{var}$ (variable renewables), '
             r'followed by the dispatchable term. M6 does not pass the cointegration '
             r'protocol. Bootstrap confidence intervals use 2{,}000 residual '
             r'resamples, rescaled for degrees of freedom. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T7_robustness.tex', '\n'.join(body))


def _ci(d, k=2):
    return f"[{d['lo']:.{k}f}, {d['hi']:.{k}f}]"


WALD = (('M1', 'Fuel imported (M1)'), ('M8', 'Fuel imported, trend (M8)'),
        ('B1', 'Fuel burned (B1)'), ('B8', 'Fuel burned, trend (B8)'))


def t8_displacement(S):
    """Long-run coefficients as fossil MWh per MWh, comparable across sources."""
    names = {'lnRE': 'Renewables', 'lnRE_disp': 'Dispatchable renewables',
             'lnRE_var': 'Variable renewables', 'lnEC': 'Consumption', 'nucsh': 'Nuclear'}
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Fossil generation displaced per MWh}', r'\label{tab:displacement}',
            r'\footnotesize', r'\setlength{\tabcolsep}{4pt}',
            r'\begin{tabular}{@{}llrrrlrr@{}}', r'\toprule',
            r'& & & One-for-one & \multicolumn{2}{c}{Average (7.75 TJ/GWh)} & '
            r'\multicolumn{2}{c}{Single fuel} \\',
            r'\cmidrule(lr){5-6}\cmidrule(lr){7-8}',
            r'Spec. & 1 MWh more of & Coef. & coef. & MWh & 95\% CI & Gas & Coal \\', r'\midrule']
    for k, lab in (('M1', 'M1'), ('M8', 'M8 (trend)'), ('M4', 'M4 (split)')):
        d = S[k]['displacement']
        for i, v in enumerate([v for v in names if f'{v}@{R.HEAT_RATE}' in d]):
            c = d[f'{v}@{R.HEAT_RATE}']
            sign = 1 if v == 'lnEC' else -1
            body.append(' & '.join([
                lab if i == 0 else '', names[v],
                f"{S[k]['long_run'][v]['beta']:.3f}", f"{sign * c['one_for_one']:.3f}",
                f"{c['ratio']:.2f}", _ci(c), f"{d[f'{v}@{R.HEAT_GAS}']['ratio']:.2f}",
                f"{d[f'{v}@{R.HEAT_COAL}']['ratio']:.2f}"]) + r' \\')
        body.append(r'\addlinespace')
    body += [r'\bottomrule', r'\end{tabular}', r'\begin{tablenotes}\footnotesize',
             r'\item Change in coal- and gas-fired generation (MWh) per additional MWh, '
             'evaluated at transition-sample means. ``One-for-one coef.\u0027\u0027 is the value the '
             r'coefficient would take under full displacement. The response to consumption holds nuclear output, '
             r'not its share, fixed, so it is not the ratio of the two columns before it. The heat rate is the 2016--2025 average '
             r'for power companies; the last two columns use the averages for gas (6.83) and coal '
             r'(8.83) alone, since the plant that responds need not be average. Uncertainty in the '
             r'heat rate is not included in the intervals, which are bootstrap percentiles and '
             r'are not adjusted for the choice of specification.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T8_displacement.tex', '\n'.join(body))


def t14_wald(S):
    """Can the per-MWh responses be told apart from one, and from each other?"""
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Tests on the per-MWh responses}', r'\label{tab:wald}',
            r'\footnotesize', r'\setlength{\tabcolsep}{4pt}',
            r'\begin{tabular}{@{}lrrrrrr@{}}', r'\toprule',
            r' & \multicolumn{3}{c}{Response (MWh)} & \multicolumn{3}{c}{$p$-value of $H_0$} \\',
            r'\cmidrule(lr){2-4}\cmidrule(lr){5-7}',
            r'Specification & $RE$ & $EC$ & Nuclear & $RE=1$ & All equal & All $=1$ \\', r'\midrule']
    for k, lab in WALD:
        w = S[k]['wald']
        body.append(lab + ''.join(f' & {x:.2f}' for x in w['size'].values()) + ''.join(
            ' & ' + ('$<0.001$' if w[c] < 0.001 else fmt(w[c]))
            for c in ('p_re_full', 'p_equal', 'p_all_one')) + r' \\')
    body += [r'\bottomrule', r'\end{tabular}', r'\begin{tablenotes}\footnotesize',
             r'\item Responses in absolute size, at 7.75 TJ/GWh. Delta-method Wald tests. $RE=1$ is full '
             r'displacement. Failure to reject equality does not show that the responses are equal.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T14_wald.tex', '\n'.join(body))


def t9_sensitivity():
    d = pd.read_csv(os.path.join(RES, 'sensitivity.csv')).fillna('')
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Sensitivity of the primary specification}', r'\label{tab:sensitivity}',
            r'\footnotesize', r'\setlength{\tabcolsep}{4pt}', r'\begin{tabular}{@{}llrrrrl@{}}', r'\toprule',
            r'Change & Variant & $N$ & $\eta_{RE}$ & $p$ & MWh per MWh & 95\% CI \\', r'\midrule']
    prev = None
    for _, r in d.iterrows():
        body.append(' & '.join([r.group if r.group != prev else '', r.case, str(r.nobs),
                                f'{r.beta:.3f}{stars(r.p)}', fmt(r.p), f'{r.ratio:.2f}',
                                f'[{r.ratio_lo:.2f}, {r.ratio_hi:.2f}]']) + r' \\')
        prev = r.group
    body += [r'\bottomrule', r'\end{tabular}', r'\begin{tablenotes}\footnotesize',
             r'\item Each row changes one element of M1 (lag order fixed at $p=2$, $q=1$). '
             r'MWh per MWh as in Table~\ref{tab:displacement} at 7.75 TJ/GWh. Every variant '
             r'estimated is shown. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T9_sensitivity.tex', '\n'.join(body))


def t10_split(S):
    m, sp = S['M4'], S['M4']['split']
    tr = sp['with_trend']
    lr, d = m['long_run'], m['displacement']
    row = lambda lab, *c: lab + ' & ' + ' & '.join(c) + r' \\'
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Dispatchable and variable renewables (specification M4)}',
            r'\label{tab:split}', r'\small', r'\begin{tabular}{@{}lrrrl@{}}', r'\toprule',
            r' & Coef. & $p$ & MWh per MWh & 95\% CI \\', r'\midrule']
    for v, lab in (('lnRE_disp', r'Dispatchable ($\ln RE^{disp}$)'),
                   ('lnRE_var', r'Variable ($\ln RE^{var}$)')):
        c = d[f'{v}@{R.HEAT_RATE}']
        body.append(row(lab, f"{lr[v]['beta']:.4f}", fmt(lr[v]['p']), f"{c['ratio']:.2f}", _ci(c)))
    e, q = sp['diff_elasticity'], sp['diff_per_mwh']
    rng = lambda q: '$<0.001$' if q[1] < 0.001 else f'{q[0]:.3f}--{q[1]:.3f}'
    z = lambda x: f"[{x['diff'] - 1.96 * x['se']:.2f}, {x['diff'] + 1.96 * x['se']:.2f}]"
    body += [row('Difference, elasticities', f"{e['diff']:.4f}", fmt(e['p']), '', ''),
             row('Difference, per MWh', '', fmt(q['p']), f"{q['diff']:.2f}", z(q)),
             r'\addlinespace', r'\multicolumn{5}{@{}l}{\textit{With a linear trend}} \\',
             row('Dispatchable', '', '', f"{tr['disp']['ratio']:.2f}", _ci(tr['disp'])),
             row('Variable', '', '', f"{tr['var']['ratio']:.2f}", _ci(tr['var'])),
             row('Difference, per MWh', '', fmt(tr['diff_per_mwh']['p']),
                 f"{tr['diff_per_mwh']['diff']:.2f}", z(tr['diff_per_mwh'])),
             r'\midrule', r'\multicolumn{5}{@{}l}{\textit{Difference across lag orders within '
             r'2 AIC points of the best}} \\',
             r' & \multicolumn{2}{r}{Range of $p$} & \multicolumn{2}{r}{$p<0.05$, per MWh} \\']
    for k, base in (('M4', 'Imports'), ('B4', 'Fuel burned')):
        for lab, rg in ((base, S[k]['split']['lag_range']),
                        (base + ', trend', S[k]['split']['with_trend']['lag_range'])):
            body.append(f"{lab} & \\multicolumn{{2}}{{r}}{{{rng(rg['p_mwh'])}}} & "
                        f"\\multicolumn{{2}}{{r}}{{{rg['n_sig_mwh']} of {rg['n']}}}" + r' \\')
    body += [r'\bottomrule', r'\end{tabular}', r'\begin{tablenotes}\footnotesize',
             r'\item Intervals for each source are bootstrap percentiles; $p$-values and intervals for '
             r'differences use the delta method. Conversion at 7.75 TJ/GWh. Lag orders are selected by AIC '
             r'in each case. Orders within 2 AIC points use the same data, so the counts are not '
             r'independent tests.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T10_split.tex', '\n'.join(body))


def fuel_rows(S):
    """(label, coef, p, MWh, CI) for the fuel-burned estimates, shared by both outputs."""
    c8 = f'@{R.HEAT_RATE}'
    out = []
    for k, title in (('M1', 'Fuel imported (M1)'), ('B1', 'Fuel burned (B1)'),
                     ('B8', 'Fuel burned, with trend (B8)'), ('B4', 'Fuel burned, split (B4)')):
        for v, nm in (('lnRE', 'Renewables'), ('lnRE_disp', 'Dispatchable renewables'),
                      ('lnRE_var', 'Variable renewables'), ('lnEC', 'Consumption'),
                      ('nucsh', 'Nuclear')):
            d = S[k]['displacement'].get(v + c8)
            if d:
                r = S[k]['long_run'][v]
                out.append((title, nm, r['beta'], r['p'], d['ratio'], d['lo'], d['hi']))
    return out


def t11_fuel(S):
    """Fuel burned for power in place of fuel imported, and its variants."""
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Fuel burned for power generation}', r'\label{tab:fuel}',
            r'\footnotesize', r'\setlength{\tabcolsep}{3pt}',
            r'\begin{tabular}{@{}llrrrl@{}}', r'\toprule',
            r'Dependent variable & 1 MWh more of & Coef. & $p$ & MWh & 95\% CI \\', r'\midrule']
    prev = None
    for t, nm, b, p, m, lo, hi in fuel_rows(S):
        if prev not in (None, t):
            body.append(r'\addlinespace')
        body.append(f"{t if t != prev else ''} & {nm} & {b:.3f}{stars(p)} & {fmt(p)} & {m:.2f} & "
                    f'[{lo:.2f}, {hi:.2f}]' + r' \\')
        prev = t
    body += [r'\midrule', r'\multicolumn{6}{@{}l}{\textit{Variants, renewables only '
             r'(lag order fixed at $p=2$, $q=1$)}} \\']
    for _, r in pd.read_csv(os.path.join(RES, 'fuel_variants.csv')).iterrows():
        body.append(f'\\multicolumn{{2}}{{@{{}}l}}{{{r.case}}} & {r.beta:.3f}{stars(r.p)} & '
                    f'{fmt(r.p)} & {r.ratio:.2f} & [{r.ratio_lo:.2f}, {r.ratio_hi:.2f}]' + r' \\')
    body += [r'\bottomrule', r'\end{tabular}', r'\begin{tablenotes}\footnotesize',
             r'\item Fuel burned is steam coal, sub-bituminous coal and LNG used by Taipower and '
             r"independent power producers. ``All fuels, official toe'' adds oil products and uses "
             r"the source's own energy conversion. MWh as in Table~\ref{tab:displacement} at 7.75 "
             r'TJ/GWh; bootstrap intervals, delta-method $p$-values. Every variant estimated is shown. '
             r'$^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T11_fuel.tex', '\n'.join(body))


def t12_consumption():
    """Sensitivity of the renewable estimate to the consumption coefficient."""
    d = pd.read_csv(os.path.join(RES, 'consumption_checks.csv'))
    names = {'unrestricted': 'As estimated', 'consumption one-for-one': 'Fixed at one',
             }
    lab = {'M1': 'Fuel imported (M1)', 'M8': 'Fuel imported, trend (M8)',
           'B1': 'Fuel burned (B1)', 'B8': 'Fuel burned, trend (B8)'}
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Renewable displacement and the consumption response}',
            r'\label{tab:consumption}', r'\footnotesize', r'\setlength{\tabcolsep}{3pt}',
            r'\begin{tabular}{@{}llrrlr@{}}', r'\toprule',
            r' & & Consumption & \multicolumn{2}{c}{Renewables} & $p$ of \\',
            r'Dependent variable & Consumption term & MWh & MWh & 95\% CI & restriction \\',
            r'\midrule']
    for k in lab:
        for i, (_, r) in enumerate(d[d.spec == k].iterrows()):
            p = r.p_restriction
            body.append(f"{lab[k] if i == 0 else ''} & {names[r.case]} & {r.ec_ratio:.2f} & "
                        f'{r.ratio:.2f} & [{r.ratio_lo:.2f}, {r.ratio_hi:.2f}] & '
                        + ('' if np.isnan(p) else '$<0.001$' if p < 0.001 else fmt(p)) + r' \\')
        body.append(r'\addlinespace')
    body += [r'\bottomrule', r'\end{tabular}', r'\begin{tablenotes}\footnotesize',
             r'\item Change in fossil generation (MWh) per additional MWh, at 7.75 TJ/GWh. '
             r"``Fixed at one'' imposes a one-for-one long-run response to consumption; the last "
             r'column is the $F$-test of that restriction. Bootstrap intervals.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T12_consumption.tex', '\n'.join(body))


def window_rows():
    """[(window, [(consumption, renewables) for M1, M8, B1, B8])]."""
    d = pd.read_csv(os.path.join(RES, 'consumption_windows.csv')).set_index(['window', 'spec'])
    return [(w, [(d.ec_ratio[w, k], d.ratio[w, k]) for k in ('M1', 'M8', 'B1', 'B8')])
            for w, _ in R.WINDOWS]


def t13_windows():
    """Consumption averaged forward over windows of different length."""
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Consumption averaged over the current and later months}',
            r'\label{tab:windows}', r'\footnotesize', r'\setlength{\tabcolsep}{4pt}',
            r'\begin{tabular}{@{}lrrrrrrrr@{}}', r'\toprule',
            r' & \multicolumn{4}{c}{Fuel imported} & \multicolumn{4}{c}{Fuel burned} \\',
            r'\cmidrule(lr){2-5}\cmidrule(lr){6-9}',
            r' & \multicolumn{2}{c}{M1} & \multicolumn{2}{c}{M8 (trend)} & '
            r'\multicolumn{2}{c}{B1} & \multicolumn{2}{c}{B8 (trend)} \\',
            r'Window' + r' & $EC$ & $RE$' * 4 + r' \\', r'\midrule']
    for w, v in window_rows():
        body.append(w + ''.join(f' & {a:.2f} & {b:.2f}' for a, b in v) + r' \\')
    body += [r'\bottomrule', r'\end{tabular}', r'\begin{tablenotes}\footnotesize',
             r'\item Change in fossil generation (MWh) per additional MWh of consumption ($EC$) and '
             r'renewables ($RE$), at 7.75 TJ/GWh. All rows use the same sample, ending in 2025:10. '
             r'Windows weight months equally unless stated.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T13_windows.tex', '\n'.join(body))


# ================================================================ numbers quoted in text
def numbers(panel, S):
    """Every estimate quoted in the prose, as text, under one key each.

    Written twice: numbers.tex for the paper (``\\res{key}``) and _variables.yml
    for the Quarto book (``{{< var key >}}``), so prose cannot drift from tables.
    """
    N = {}
    ci = lambda lo, hi, k: f'[{lo:.{k}f}, {hi:.{k}f}]'
    pv = lambda p: '< 0.001' if p < 0.001 else f'= {p:.3f}'     # reads after "p"
    for k in (*R.SPECS, *R.FUEL_SPECS):
        v = S[k]
        n = k.lower()
        N[f'{n}-eta'] = f"{v['eta_re']:.3f}"
        N[f'{n}-p'] = pv(v['eta_re_p'])
        N[f'{n}-ci'] = ci(*v['eta_re_ci_boot'], 3)
        N[f'{n}-ci-delta'] = ci(*v['eta_re_ci_delta'], 3)
        N[f'{n}-lam'] = f"{v['lam_y']:.3f}"
        N[f'{n}-root'] = f"{v['ar_root_modulus']:.2f}"
        N[f'{n}-n'], N[f'{n}-k'] = str(v['nobs']), str(v['n_params'])
        N[f'{n}-F'] = f"{v['bounds']['F']:.2f}"
        N[f'{n}-cvhi'] = f"{v['bounds']['cv_sim_99'][1]:.2f}"
        for t in ('LB', 'ARCH', 'JB', 'RESET'):
            N[f'{n}-{t}'] = pv(v['diagnostics'][f'{t}_p'])
        N[f'{n}-pv'] = pv(v['eta_re_p']).replace('= ', '').replace('< ', '<')   # table cell
        N[f'{n}-r2'] = f"{v['diagnostics']['R2_adj']:.3f}"
        N[f'{n}-vif'] = f"{v['vif_max']:.2f}"
        N[f'{n}-pFind'] = pv(v['mcnown']['F_ind_p'])
        for c, r in v['long_run'].items():
            N[f"{n}-{c.replace('_', '')}"] = f"{r['beta']:.3f}"
            N[f"{n}-{c.replace('_', '')}-p"] = pv(r['p'])
        if 'wald' in v:
            for c, tag in (('p_re_full', 'full'), ('p_equal', 'equal'), ('p_all_one', 'one')):
                N[f'{n}-wald-{tag}'] = pv(v['wald'][c])
        for h, tag in ((R.HEAT_GAS, 'gas'), (R.HEAT_COAL, 'coal')):       # renewables only
            r = v.get('displacement', {}).get(f'lnRE@{h}')
            if r:
                N[f'{n}-lnRE-mwh-{tag}'] = f"{abs(r['ratio']):.2f}"
        for key, r in v.get('displacement', {}).items():
            c, h = key.split('@')
            if float(h) == R.HEAT_RATE:
                c = c.replace('_', '')
                N[f'{n}-{c}-mwh'] = f"{abs(r['ratio']):.2f}"
                N[f'{n}-{c}-mwh-ci'] = ci(r['lo'], r['hi'], 2)
                N[f'{n}-{c}-one'] = f"{r['one_for_one']:.3f}"
    sp = S['M4']['split']
    N['split-p'] = pv(sp['diff_elasticity']['p'])
    N['split-p-mwh'] = pv(sp['diff_per_mwh']['p'])
    N['split-p-trend'] = pv(sp['with_trend']['diff_per_mwh']['p'])
    N['split-var-trend-ci'] = ci(sp['with_trend']['var']['lo'], sp['with_trend']['var']['hi'], 2)
    N['split-disp-growth'] = f"{abs(100 * sp['disp_growth_2016_2025']):.0f}"
    sr = pd.read_csv(os.path.join(RES, 'M1_shortrun.csv'), index_col=0)
    N['m1-break'] = f"{sr.coef['D_break']:.3f}"
    N['m1-break-p'] = pv(sr.p['D_break'])
    m = S['M10']
    N.update({'roll-n': str(m['n_windows']), 'roll-max': f"{m['beta_max']:.2f}",
              'roll-last': f"{m['beta_last']:.3f}", 'roll-last-ci': ci(*m['last_ci'], 3),
              'roll-pos': str(m['n_sig_pos']), 'roll-neg': str(m['n_sig_neg'])})
    b, f = S['break_search']
    N.update({'brk-F': f"{b['sup_F']:.2f}", 'brk-p': pv(b['p_boot']), 'brk-date': b['date'],
              'brk-full-date': f['date']})
    d = pd.read_csv(os.path.join(RES, 'sensitivity.csv')).set_index('case')
    N['sens-min'], N['sens-max'] = f'{d.beta.max():.3f}', f'{d.beta.min():.3f}'
    N['sens-mwh-min'] = f'{d.ratio.abs().min():.2f}'
    N['sens-mwh-max'] = f'{d.ratio.abs().max():.2f}'
    N['sens-n'] = str(len(d) - 1)
    N['sens-nobreak'] = f"{d.beta['No break dummy']:.3f}"
    N['sens-nobreak-p'] = pv(d.p['No break dummy'])
    N['sens-lng-52'] = f"{d.beta['LNG at 52.0 GJ/t']:.3f}"
    N['sens-lng-54'] = f"{d.beta['LNG at 54.4 GJ/t']:.3f}"
    ur = pd.read_csv(os.path.join(RES, 'unit_root.csv')).set_index(['sample', 'var'])
    N['adf-ffi'] = pv(ur.adf_level_p['transition', 'lnFFI_power'])
    N['adf-ffi-sa'] = pv(ur.adf_sa_p['transition', 'lnFFI_power'])
    N['adf-redisp-sa'] = pv(ur.adf_sa_p['transition', 'lnRE_disp'])
    y = panel.groupby(panel.index.year).sum(numeric_only=True)
    chg = lambda c: (y[c][2025] - y[c][2016]) / 1e6
    N.update({'d-re': f"{chg('re_mwh'):.1f}", 'd-ec': f"{chg('ec_mwh'):.1f}",
              'd-nuc': f"{abs(chg('nuc_mwh')):.1f}",
              'ffi-growth': f"{100 * (y.ffi_pwr_TJ[2025] / y.ffi_pwr_TJ[2016] - 1):.1f}",
              'boot-shrink': f"{100 * (1 - np.sqrt(1 - S['M1']['n_params'] / S['M1']['nobs'])):.0f}"})

    f4 = S['B4']['split']
    N['b4-split-p'] = pv(f4['diff_per_mwh']['p'])
    N['b4-var-trend'] = f"{f4['with_trend']['var']['ratio']:.2f}"
    N['b4-var-trend-ci'] = ci(f4['with_trend']['var']['lo'], f4['with_trend']['var']['hi'], 2)
    for k in ('M4', 'B4'):
        for tag, g in (('', S[k]['split']['lag_range']),
                       ('-trend', S[k]['split']['with_trend']['lag_range'])):
            N[f'{k.lower()}-lag{tag}-n'] = str(g['n'])
            N[f'{k.lower()}-lag{tag}-sig'] = str(g['n_sig_mwh'])
            N[f'{k.lower()}-lag{tag}-sig-e'] = str(g['n_sig_elast'])
            N[f'{k.lower()}-lag{tag}-lo'] = f"{g['p_mwh'][0]:.3f}"
            N[f'{k.lower()}-lag{tag}-hi'] = f"{g['p_mwh'][1]:.3f}"
    N['split-var-trend'] = f"{sp['with_trend']['var']['ratio']:.2f}"
    cc = pd.read_csv(os.path.join(RES, 'consumption_checks.csv')).set_index(['spec', 'case'])
    for k in ('M1', 'M8', 'B1', 'B8'):
        r = cc.loc[k, 'consumption one-for-one']
        N[f'{k.lower()}-ec1-mwh'] = f'{abs(r.ratio):.2f}'
        N[f'{k.lower()}-ec1-mwh-ci'] = ci(r.ratio_lo, r.ratio_hi, 2)
        N[f'{k.lower()}-ec1-p'] = pv(r.p_restriction)
    for k, v in zip(('m1', 'm8', 'b1', 'b8'), zip(*[v for _, v in window_rows()])):
        ec, re_ = [a for a, _ in v], [abs(b) for _, b in v]
        N[f'{k}-win0-ec'], N[f'{k}-win3-ec'] = f'{ec[0]:.2f}', f'{ec[3]:.2f}'
        N[f'{k}-win0-re'], N[f'{k}-win3-re'] = f'{re_[0]:.2f}', f'{re_[3]:.2f}'
        for tag, z in (('ec', ec), ('re', re_)):
            N[f'{k}-win-{tag}-lo'], N[f'{k}-win-{tag}-hi'] = f'{min(z):.2f}', f'{max(z):.2f}'
    N['ec-aux-r2'] = f"{100 * S['consumption_aux']['ec_aux_r2']:.0f}"
    N['ec-aux-sd'] = f"{100 * S['consumption_aux']['ec_resid_sd']:.1f}"
    fv = pd.read_csv(os.path.join(RES, 'fuel_variants.csv')).set_index('case')
    N['fuel-toe-mwh'] = f"{abs(fv.ratio['All fuels, official toe']):.2f}"
    N['fuel-nat-mwh'] = f"{abs(fv.ratio['Nationwide incl. autoproducers']):.2f}"
    N['fuel-nat-toe-mwh'] = f"{abs(fv.ratio['Nationwide, all fuels, official toe']):.2f}"
    oil = (y.oil_kbbl * 5.7332 / y.ffi_all_TJ).loc[:2025]
    N['fuel-growth'] = f"{100 * (y.fuel_pwr_TJ[2025] / y.fuel_pwr_TJ[2016] - 1):.1f}"
    tg = pd.read_csv(os.path.join(ROOT, 'data', 'FUEL', 'thermal_generation_annual.csv'),
                     index_col=0).loc[2016:2025].sum(axis=1)
    hr = y.fuel_pwr_TJ.loc[2016:2025] / tg
    h = y.fuel_pwr_TJ.loc[2016:2025].sum() / tg.sum()
    fb = pd.read_csv(os.path.join(ROOT, 'data', 'FUEL', 'fuel_power_industry.csv'),
                     encoding='utf-8-sig', index_col=0).loc['2016-01':'2025-12'].sum()
    gen = pd.read_csv(os.path.join(ROOT, 'data', 'FUEL', 'thermal_generation_annual.csv'),
                      index_col=0).loc[2016:2025].sum()
    gas = fb['進口液化天然氣 (千立方公尺)'] * 36.467 / 1e3 / gen.gas_gwh
    coal = (fb['煙煤-燃料煤 (公噸)'] * 24.476 + fb['亞煙煤 (公噸)'] * 19.7198) / 1e3 / gen.coal_gwh
    # the constants in run_specs.py must keep matching the data
    assert max(abs(h - R.HEAT_RATE), abs(gas - R.HEAT_GAS), abs(coal - R.HEAT_COAL)) < 0.006
    q = panel.loc['2016-01':]
    N.update({'heat': f'{R.HEAT_RATE}', 'heat-gas': f'{R.HEAT_GAS}', 'heat-coal': f'{R.HEAT_COAL}',
              'pj-2016': f'{y.ffi_pwr_TJ[2016] / 12e3:.1f}', 'pj-2025': f'{y.ffi_pwr_TJ[2025] / 12e3:.1f}',
              'pf-peak': f'{q.pf_index.max():.1f}', 'pf-start': f'{q.pf_index.iloc[0]:.1f}',
              'oil-lo': f'{100 * oil.min():.0f}', 'oil-hi': f'{100 * oil.max():.0f}',
              **{f'{n}-sh-{Y}': f'{100 * t * gj / 1e3 / y.ffi_pwr_TJ[Y]:.1f}' for Y in (2016, 2025)
                 for n, t, gj in (('lng', y.lng_t[Y], 48.1364), ('steam', y.steam_t[Y], 24.476))}})
    N.update({'heat-obs': f'{h:.2f}', 'heat-2016': f'{hr[2016]:.1f}', 'heat-2025': f'{hr[2025]:.1f}',
              'imp-burn': f'{(y.ffi_pwr_TJ / y.fuel_pwr_TJ).loc[2016:2025].mean():.2f}'})

    path = os.path.join(TAB, 'numbers.tex')
    with open(path, 'w') as fh:
        fh.write('% Generated by scripts/make_outputs.py -- do not edit.\n')
        fh.write('\\makeatletter\n')
        for k, v in N.items():
            t = v
            t = t if k in ('brk-date', 'brk-full-date') else rf'\ensuremath{{{t}}}'
            if k in ('brk-date', 'brk-full-date'):
                t = t.replace('-', ':')
            fh.write(rf'\@namedef{{res@{k}}}{{{t}}}' + '\n')
        fh.write('\\newcommand{\\res}[1]{\\ifcsname res@#1\\endcsname'
                 '\\csname res@#1\\endcsname\\else'
                 '\\GenericError{}{Unknown result key: #1}{}{}\\fi}\n\\makeatother\n')
    print('  ', path)
    path = os.path.join(ROOT, 'quarto', '_variables.yml')
    with open(path, 'w') as fh:
        fh.write('# Generated by scripts/make_outputs.py -- do not edit.\n')
        for k, v in N.items():
            fh.write(f'{k}: "{v.replace("-", chr(0x2212)) if "date" not in k else v}"\n')
    print('  ', path)


def book_tables(S):
    """Markdown versions of the main tables, included by the Quarto book."""
    out = os.path.join(ROOT, 'quarto', '_tables')
    os.makedirs(out, exist_ok=True)
    minus = lambda t: t.replace('-', chr(0x2212))
    est = lambda *c: ' | '.join(minus(x) for x in c)
    pv = lambda p: '<0.001' if p < 0.001 else f'{p:.3f}'
    c8 = f'@{R.HEAT_RATE}'

    names = {'lnRE': r'$\ln RE$', 'lnEC': r'$\ln EC$', 'nucsh': r'$NUC^{share}$',
             'lnER': r'$\ln ER$', 'lnPF': r'$\ln PF$'}
    lr = ['| Regressor | β | SE | p |', '|---|---:|---:|---:|']
    for v, lab in names.items():
        r = S['M1']['long_run'][v]
        lr.append(f"| {lab} | {est(f'{r['beta']:.4f}', f'{r['se']:.4f}')} | {pv(r['p'])} |")

    disp = ['| Spec | 1 MWh more of | Coef. | One-for-one coef. | MWh | 95% CI |',
            '|---|---|---:|---:|---:|---|']
    src = {'lnRE': 'Renewables', 'lnRE_disp': 'Dispatchable renewables',
           'lnRE_var': 'Variable renewables', 'lnEC': 'Consumption', 'nucsh': 'Nuclear'}
    for k, lab in (('M1', 'M1'), ('M8', 'M8 (trend)'), ('M4', 'M4 (split)')):
        for v, nm in src.items():
            d = S[k]['displacement'].get(v + c8)
            if d:
                one = d['one_for_one'] * (1 if v == 'lnEC' else -1)
                beta = S[k]['long_run'][v]['beta']
                disp.append(f"| {lab} | {nm} | "
                            f"{est(f'{beta:.3f}', f'{one:.3f}', f'{d['ratio']:.2f}', _ci(d))} |")

    labels = {'M1': 'Main: power-type fuels, 2016+', 'M2': 'All fossil fuels',
              'M3': 'Full sample from 2000', 'M4': 'Split: variable renewables',
              'M5': 'Drop nuclear share', 'M6': 'Quarterly (not cointegrated)',
              'M7': 'Fourier seasonality', 'M8': 'Linear trend added',
              'M9': 'Fuel-specific prices'}
    rob = [r'| Spec | Variation | $\eta_{RE}$ | p | Bootstrap 95% CI |', '|---|---|---:|---:|---|']
    for k, lab in labels.items():
        v = S[k]
        lo, hi = v['eta_re_ci_boot']
        rob.append(f"| {k} | {lab} | {est(f'{v['eta_re']:.4f}')} | {pv(v['eta_re_p'])} | "
                   f"{est(f'[{lo:.3f}, {hi:.3f}]')} |")
        if 'split' in v:
            d, (lo, hi) = v['long_run']['lnRE_disp'], v['split']['disp_ci_boot']
            rob.append(f"| | Split: dispatchable renewables | {est(f'{d['beta']:.4f}')} | "
                       f"{pv(d['p'])} | {est(f'[{lo:.3f}, {hi:.3f}]')} |")

    sp = S['M4']['split']
    split = ['| | MWh per MWh | 95% CI | p |', '|---|---:|---|---:|']
    for tag, a, b, q in (
            ('', S['M4']['displacement']['lnRE_disp' + c8],
             S['M4']['displacement']['lnRE_var' + c8], sp['diff_per_mwh']),
            (', with trend', sp['with_trend']['disp'], sp['with_trend']['var'],
             sp['with_trend']['diff_per_mwh'])):
        split += [f"| Dispatchable{tag} | {est(f'{a['ratio']:.2f}', _ci(a))} | |",
                  f"| Variable{tag} | {est(f'{b['ratio']:.2f}', _ci(b))} | |",
                  f"| Difference{tag} | {est(f'{q['diff']:.2f}', f'[{q['diff'] - 1.96 * q['se']:.2f}, {q['diff'] + 1.96 * q['se']:.2f}]')}"
                  f" | {pv(q['p'])} |"]
    fuel = ['| Dependent variable | 1 MWh more of | Coef. | p | MWh | 95% CI |',
            '|---|---|---:|---:|---:|---|']
    fuel += [f"| {t} | {nm} | {est(f'{b:.3f}')} | {pv(p)} | {est(f'{m:.2f}', f'[{lo:.2f}, {hi:.2f}]')} |"
             for t, nm, b, p, m, lo, hi in fuel_rows(S)]
    cons = ['| Dependent variable | Treatment of consumption | Consumption MWh | Renewables MWh | 95% CI |',
            '|---|---|---:|---:|---|']
    for _, r in pd.read_csv(os.path.join(RES, 'consumption_checks.csv')).iterrows():
        cons.append(f"| {r.spec} | {r.case.capitalize()} | "
                    f"{est(f'{r.ec_ratio:.2f}', f'{r.ratio:.2f}', f'[{r.ratio_lo:.2f}, {r.ratio_hi:.2f}]')} |")
    lagt = ['| Dependent variable | Orders | p per MWh | p < 0.05 |', '|---|---:|---|---:|']
    for k, base in (('M4', 'Imports'), ('B4', 'Fuel burned')):
        for lab, g in ((base, S[k]['split']['lag_range']),
                       (base + ', trend', S[k]['split']['with_trend']['lag_range'])):
            a, b = g['p_mwh']
            lagt.append(f"| {lab} | {g['n']} | {'<0.001' if b < 0.001 else f'{a:.3f}–{b:.3f}'} | "
                        f"{g['n_sig_mwh']} |")
    win = ['| Window | M1 EC | M1 RE | M8 EC | M8 RE | B1 EC | B1 RE | B8 EC | B8 RE |',
           '|---|' + '---:|' * 8]
    for w, v in window_rows():
        win.append(f'| {w} | ' + ' | '.join(est(f'{a:.2f}', f'{b:.2f}') for a, b in v) + ' |')
    wald = ['| Specification | RE | EC | Nuclear | p: RE = 1 | p: all equal | p: all = 1 |',
            '|---|' + '---:|' * 6]
    for k, lab in WALD:
        w = S[k]['wald']
        wald.append(f'| {lab} | ' + ' | '.join(f'{x:.2f}' for x in w['size'].values()) + ' | '
                    + ' | '.join(pv(w[c]) for c in ('p_re_full', 'p_equal', 'p_all_one')) + ' |')
    for name, rows in (('wald', wald), ('windows', win), ('consumption', cons), ('lagrange', lagt), ('fuel', fuel), ('longrun', lr), ('displacement', disp), ('robustness', rob),
                       ('split', split)):
        path = os.path.join(out, f'_{name}.md')
        with open(path, 'w') as fh:
            fh.write('\n'.join(rows) + '\n')
        print('  ', path)
    # the book keeps its own copies of the figures
    img = os.path.join(ROOT, 'quarto', 'images')
    for f in sorted(os.listdir(FIG)):
        shutil.copyfile(os.path.join(FIG, f), os.path.join(img, f))


# =========================================================================== figures
def f1_dependence(panel):
    fig, ax = plt.subplots(figsize=(6.2, 3.2))
    t = panel.index.to_timestamp()
    yr = panel.dep_pct.groupby(panel.index.year).mean()
    ty = pd.to_datetime([f'{y}-07-01' for y in yr.index])
    sns.lineplot(x=t, y=panel.dep_pct.values, ax=ax, color=BLUE['light'],
                 lw=0.9, label='Monthly')
    sns.lineplot(x=ty, y=yr.values, ax=ax, color=BLUE['dark'], lw=1.8,
                 label='Annual mean')
    ax.annotate(f'2024: {yr.loc[2024]:.2f}%', xy=(ty[list(yr.index).index(2024)], yr.loc[2024]),
                xytext=(pd.Timestamp('2014-06-01'), 95.3), fontsize=8,
                color=INK['secondary'],
                arrowprops=dict(arrowstyle='->', lw=0.7, color=INK['muted']))
    ax.set_ylabel('Imported energy / energy supply (%)')
    ax.set_xlabel('')
    ax.set_title('Taiwan energy import dependence, 2000:01–2026:01',
                 color=INK['primary'], loc='left')
    legend(ax, loc='lower left')
    sns.despine(ax=ax)
    savefig(fig, 'F1_dependence')


def f2_ffi_re(panel):
    """Small multiples, not a dual axis.

    A twin y-axis would let the two scales be aligned arbitrarily and so invent a
    correlation that is not in the data. Two stacked panels on a shared x-axis
    show the levels honestly and still let the reader read co-movement.
    """
    fig, axes = plt.subplots(2, 1, figsize=(6.2, 4.4), sharex=True,
                             gridspec_kw={'hspace': 0.28})
    t = panel.index.to_timestamp()
    for ax, (vals, ylab, title, color) in zip(axes, [
            (panel.ffi_pwr_TJ / 1000, 'PJ per month',
             r'Power-type fossil fuel imports ($FFI^{power}$)', SERIES[0]),
            (panel.re_mwh / 1e6, 'TWh per month',
             'Renewable generation ($RE$)', SERIES[1])]):
        sns.lineplot(x=t, y=vals.values, ax=ax, color=color, lw=1.1)
        ax.set_ylabel(ylab)
        ax.set_title(title, color=INK['primary'], loc='left')
        ax.axvline(pd.Timestamp('2016-01-01'), color=INK['muted'], lw=0.8, ls=':')
        sns.despine(ax=ax)
    axes[0].annotate('transition sample starts',
                     xy=(pd.Timestamp('2016-01-01'), axes[0].get_ylim()[0]),
                     xytext=(pd.Timestamp('2006-06-01'), axes[0].get_ylim()[0] * 1.02),
                     fontsize=7, va='bottom', color=INK['secondary'],
                     arrowprops=dict(arrowstyle='->', lw=0.6, color=INK['muted']))
    axes[1].set_xlabel('')
    savefig(fig, 'F2_ffi_re')


def f3_re_mix(panel):
    """Composition shift, on a 12-month rolling mean.

    The message is a slow structural change (hydro 72% -> 14%); raw monthly data
    makes the stack a noisy comb in which neither the bands nor their labels can
    be read. Smoothing is stated in the axis label, not hidden.
    """
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    parts = [('Hydro', panel.hydro), ('Solar PV', panel.solar),
             ('Wind', panel.wind), ('Biomass and waste', panel.biomass + panel.waste)]
    sm = [(n, (v / 1e6).rolling(12, center=True).mean()) for n, v in parts]
    valid = sm[0][1].dropna().index
    t = valid.to_timestamp()
    ax.stackplot(t, *[v.loc[valid].values for _, v in sm],
                 labels=[n for n, _ in sm], colors=SERIES,
                 edgecolor='white', lw=0.4)
    ax.set_ylabel('Generation (TWh per month, 12-month mean)')
    ax.set_xlabel('')
    ax.set_title('Renewable generation mix: hydro 72% (2000) to 14% (2025)',
                 color=INK['primary'], loc='left')
    # Relief rule: aqua and yellow fall below 3:1 contrast on white, so bands
    # thick enough to hold one get a direct label anchored to that band's own
    # mid-height at the label's x position. Text stays in ink tokens. Geothermal
    # (~0.1% of the mix) is omitted from the stack.
    anchor = pd.Period('2023-06', freq='M')
    cum = 0.0
    for name, v in sm:
        h = float(v.loc[anchor])
        if h > 0.25:
            ax.text(anchor.to_timestamp(), cum + h / 2, name, fontsize=8,
                    color=INK['primary'], ha='center', va='center',
                    bbox=dict(boxstyle='round,pad=0.2', fc='white', ec='none',
                              alpha=0.8))
        cum += h
    legend(ax, loc='upper left', ncol=2)
    ax.set_ylim(0, None)
    ax.set_xlim(t.min(), t.max())
    sns.despine(ax=ax)
    savefig(fig, 'F3_re_mix')


def f4_prices(panel):
    fig, axes = plt.subplots(3, 1, figsize=(6.2, 5.6), sharex=True,
                             gridspec_kw={'hspace': 0.35})
    t = panel.index.to_timestamp()
    for ax, (col, lab, unit) in zip(axes, [
            ('p_coal', 'Coal, Australia (Newcastle f.o.b.)', 'USD per tonne'),
            ('p_lng', 'LNG, Japan (import price, c.i.f.)', 'USD per mmbtu'),
            ('pf_index', 'Divisia fuel price index (2015:12 = 100)', 'index')]):
        ax.axvspan(pd.Timestamp('2021-09-01'), pd.Timestamp('2023-03-01'),
                   color=BLUE['wash'], zorder=0, alpha=0.7)
        sns.lineplot(x=t, y=panel[col].values, ax=ax, color=BLUE['mid'], lw=1.1)
        ax.set_ylabel(unit)
        ax.set_title(lab, color=INK['primary'], loc='left')
        sns.despine(ax=ax)
    axes[0].annotate('2021\u201323 energy shock',
                     xy=(pd.Timestamp('2022-01-01'), panel.p_coal.max() * 0.95),
                     xytext=(pd.Timestamp('2012-06-01'), panel.p_coal.max() * 0.85),
                     fontsize=7, color=INK['secondary'], va='center',
                     arrowprops=dict(arrowstyle='->', lw=0.6, color=INK['muted']))
    axes[2].set_xlabel('')
    savefig(fig, 'F4_prices')


def f5_multipliers(panel, S):
    y, X, fixed = R.make_vars(panel, R.SPECS['M1'])
    fit, _ = ardl.grid_select(y, X, fixed, maxlag=2, maxorder=2)
    band = ardl.bootstrap_multipliers(fit, 'lnRE', horizon=24, nboot=500, seed=R.SEED)
    fig, ax = plt.subplots(figsize=(6.2, 3.3))
    ax.fill_between(band.index, band.lo, band.hi, color=BLUE['wash'],
                    label='Bootstrap 95% band', zorder=1)
    ax.axhline(0, color=INK['axis'], lw=0.8, zorder=2)
    ax.axhline(S['M1']['eta_re'], color=INK['muted'], ls='--', lw=1, zorder=3,
               label=rf"Long-run $\eta_{{RE}}={S['M1']['eta_re']:.4f}$")
    sns.lineplot(x=band.index, y=band.point.values, ax=ax, color=BLUE['dark'],
                 lw=1.6, marker='o', markersize=4, markeredgecolor='white',
                 markeredgewidth=0.6, label='Cumulative multiplier', zorder=4)
    ax.set_xlabel('Months after a permanent 1% increase in renewable generation')
    ax.set_ylabel(r'Cumulative response of $\ln FFI^{power}$ (%)')
    ax.set_title('Dynamic multiplier of a renewable generation shock',
                 color=INK['primary'], loc='left')
    legend(ax, loc='lower right')
    sns.despine(ax=ax)
    savefig(fig, 'F5_multipliers')


def f6_rolling(S):
    roll = pd.read_csv(os.path.join(RES, 'M10_rolling.csv'))
    x = pd.PeriodIndex(roll['end'], freq='M').to_timestamp()
    fig, ax = plt.subplots(figsize=(6.2, 3.3))
    ax.fill_between(x, roll.ci_lo, roll.ci_hi, color=BLUE['wash'],
                    label='95% confidence interval', zorder=1)
    ax.axhline(0, color=INK['axis'], lw=0.8, zorder=2)
    ax.axhline(S['M1']['eta_re'], color=INK['muted'], ls='--', lw=1, zorder=3,
               label='M1 full-window estimate')
    sns.lineplot(x=x, y=roll.beta.values, ax=ax, color=BLUE['dark'], lw=1.5,
                 label=r'Rolling $\eta_{RE}$', zorder=4)
    ax.set_ylabel(r'$\eta_{RE}$')
    ax.set_xlabel(f"Window end date ({S['M10']['window']}-month rolling window)")
    ax.set_title('Stability of the long-run renewable elasticity',
                 color=INK['primary'], loc='left')
    legend(ax, loc='upper right')
    sns.despine(ax=ax)
    savefig(fig, 'F6_rolling_eta')


def f7_cusum():
    cs = pd.read_csv(os.path.join(RES, 'M1_cusum.csv'), index_col=0, parse_dates=True)
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 2.9),
                             gridspec_kw={'wspace': 0.3})
    for i, (ax, (stat, lo, hi, title)) in enumerate(zip(axes, [
            (cs.cusum, -cs.band, cs.band, 'CUSUM'),
            (cs.cusumsq, cs.sq_lo, cs.sq_hi, 'CUSUMSQ')])):
        ax.fill_between(cs.index, lo, hi, color=BLUE['wash'], alpha=0.55,
                        label='5% band' if i == 0 else None, zorder=1)
        sns.lineplot(x=cs.index, y=stat.values, ax=ax, color=BLUE['dark'],
                     lw=1.2, zorder=3)
        ax.set_title(title, color=INK['primary'], loc='left')
        ax.set_xlabel('')
        ax.tick_params(axis='x', rotation=30)
        sns.despine(ax=ax)
    if axes[1].get_legend() is not None:
        axes[1].get_legend().remove()
    legend(axes[0], loc='lower left')
    fig.suptitle('Parameter stability, specification M1', fontsize=9.5,
                 color=INK['primary'], x=0.02, y=1.04, ha='left')
    savefig(fig, 'F7_cusum')


def f8_re_disp_vs_var(panel):
    """Dispatchable vs. variable renewables, the M4 decomposition.

    Two lines, no shading or break marker -- consistent with F1-F7. The message
    is the divergence: all of the growth is in variable output, while dispatchable
    output only fluctuates.
    """
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    t = panel.index.to_timestamp()
    sns.lineplot(x=t, y=(panel.re_disp / 1e3).values, ax=ax,
                 color=SERIES[2], lw=1.2,
                 label='Dispatchable (hydro + biomass + waste + geothermal)')
    sns.lineplot(x=t, y=(panel.re_var / 1e3).values, ax=ax,
                 color=SERIES[3], lw=1.2, label='Variable (solar + wind)')
    ax.set_ylabel('Generation (GWh per month)')
    ax.set_xlabel('')
    ax.set_title('Dispatchable versus variable renewables: '
                 'the decomposition behind M4', color=INK['primary'], loc='left')
    ax.set_xlim(t.min(), t.max())
    ax.set_ylim(0, None)
    legend(ax, loc='upper left')
    sns.despine(ax=ax)
    savefig(fig, 'F8_re_disp_vs_var')


def main():
    panel = R.load_panel()
    with open(os.path.join(RES, 'summary.json')) as f:
        S = json.load(f)

    print('LaTeX tables:')
    t1_descriptive(panel)
    t2_unitroot()
    t3_bounds(S)
    t4_longrun(S)
    t5_shortrun()
    t6_diagnostics(S)
    t7_robustness(S)
    t8_displacement(S)
    t14_wald(S)
    t9_sensitivity()
    t10_split(S)
    t11_fuel(S)
    t12_consumption()
    t13_windows()
    numbers(panel, S)

    print('Figures:')
    f1_dependence(panel)
    f2_ffi_re(panel)
    f3_re_mix(panel)
    f4_prices(panel)
    f5_multipliers(panel, S)
    f6_rolling(S)
    f7_cusum()
    f8_re_disp_vs_var(panel)
    book_tables(S)

    print(f'\n{len(os.listdir(TAB))} tables in {TAB}')
    print(f'{len(os.listdir(FIG))} files in {FIG}')


if __name__ == '__main__':
    main()
