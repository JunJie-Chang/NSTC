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
            r'\begin{tabular}{lrrrrrl}', r'\toprule',
            r'& \multicolumn{2}{c}{Level} & \multicolumn{2}{c}{First difference}'
            r' & \multicolumn{2}{c}{Zivot--Andrews} \\',
            r'\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(lr){6-7}',
            r'Variable & ADF & KPSS & ADF & KPSS & $p$ & Break \\', r'\midrule']
    for sample, title in [('transition', 'Panel A: Transition sample (2016:01--2026:01)'),
                          ('full', 'Panel B: Full sample (2000:01--2026:01)')]:
        body.append(r'\multicolumn{7}{l}{\textit{' + title + r'}} \\')
        for _, r in ur[ur['sample'] == sample].iterrows():
            body.append(' & '.join([
                PRETTY.get(r['var'], r['var']),
                fmt(r.adf_level_p), fmt(r.kpss_level_p),
                fmt(r.adf_diff_p), fmt(r.kpss_diff_p),
                fmt(r.za_p), str(r.za_break).replace('-', ':')]) + r' \\')
        if sample == 'transition':
            body.append(r'\addlinespace')
    body += [r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item Entries are $p$-values. ADF includes a constant and trend in '
             r'levels, a constant in differences; $H_0$: unit root. KPSS $H_0$: '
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
        if k == 'M10':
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
             r'zero ($F_{ind}$), which rules out the degenerate cases. Critical values '
             r'are simulated at the actual sample size (100{,}000 replications) rather '
             r'than taken from the asymptotic table. $^{*}p<0.10$, $^{**}p<0.05$, '
             r'$^{***}p<0.01$.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T3_bounds.tex', '\n'.join(body))


def t4_longrun(S):
    order = ['lnRE', 'lnRE_disp', 'lnRE_var', 'lnEC', 'nucsh', 'lnER', 'lnPF',
             'lnP_coal', 'lnP_lng']
    cols = ['M1', 'M2', 'M3', 'M4', 'M5']
    body = [r'\begin{table}[htbp]', r'\centering',
            r'\caption{Long-run coefficients}', r'\label{tab:longrun}',
            r'\footnotesize',
            r'\setlength{\tabcolsep}{4pt}',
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
             r'$\eta_{RE}$ is the coefficient on the renewable term. M1 main; '
             r'M2 $FFI^{all}$; M3 full sample; M4 renewables split into dispatchable '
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
    cols = [k for k in S if k != 'M10']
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
    body += [r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item Entries for the four tests are $p$-values; values above 0.05 mean '
             r'the null of no serial correlation, no ARCH, normality and correct '
             r'functional form is not rejected. VIF is computed on the lagged level '
             r'terms. Stability from recursive-residual CUSUM and CUSUMSQ at the 5\% '
             r'level.',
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
        if k == 'M10':
            continue
        body.append(' & '.join([
            k, tex(v['label']),
            f"{v['eta_re']:.4f}{stars(v['eta_re_p'])}",
            fmt(v['eta_re_se'], 4), fmt(v['eta_re_p'], 3),
            f"[{v['eta_re_ci_boot'][0]:.3f}, {v['eta_re_ci_boot'][1]:.3f}]"]) + r' \\')
    m10 = S['M10']
    body += [r'\midrule',
             r'\multicolumn{6}{@{}l}{\textit{M10: rolling $\eta_{RE}$, '
             f"{m10['window']}" r'-month window}} \\',
             f"\\multicolumn{{6}}{{@{{}}l}}{{{m10['n_windows']} windows; "
             f"$\\eta_{{RE}}$ ranges {m10['beta_min']:.4f} to {m10['beta_max']:.4f}, "
             f"ending at {m10['beta_last']:.4f}}} \\\\",
             r'\bottomrule', r'\end{tabular}',
             r'\begin{tablenotes}\footnotesize',
             r'\item In M4 the reported coefficient is on $\ln RE^{var}$ (variable '
             r'renewables). Bootstrap confidence intervals use 2{,}000 residual '
             r'resamples and are preferred to the delta method because $\eta_{RE}$ is '
             r'a ratio of estimates. $^{*}p<0.10$, $^{**}p<0.05$, $^{***}p<0.01$.',
             r'\end{tablenotes}', r'\end{table}', '']
    write('T7_robustness.tex', '\n'.join(body))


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
             r'Power-sector fossil fuel imports ($FFI^{power}$)', SERIES[0]),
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

    The message is a slow structural change (hydro 71% -> 15%); raw monthly data
    makes the stack a noisy comb in which neither the bands nor their labels can
    be read. Smoothing is stated in the axis label, not hidden.
    """
    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    parts = [('Hydro', panel.hydro), ('Solar PV', panel.solar),
             ('Wind', panel.wind), ('Biomass', panel.biomass)]
    sm = [(n, (v / 1e6).rolling(12, center=True).mean()) for n, v in parts]
    valid = sm[0][1].dropna().index
    t = valid.to_timestamp()
    ax.stackplot(t, *[v.loc[valid].values for _, v in sm],
                 labels=[n for n, _ in sm], colors=SERIES,
                 edgecolor='white', lw=0.4)
    ax.set_ylabel('Generation (TWh per month, 12-month mean)')
    ax.set_xlabel('')
    ax.set_title('Renewable generation mix: hydro 71% (2000) to 15% (2025)',
                 color=INK['primary'], loc='left')
    # Relief rule: aqua and yellow fall below 3:1 contrast on white, so bands
    # thick enough to hold one get a direct label anchored to that band's own
    # mid-height at the label's x position. Text stays in ink tokens; Biomass
    # (~0.7% of the mix) is a hairline and is carried by the legend alone.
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
    is entirely in the divergence: the line that has grown is the one the paper
    shows has no measurable displacement effect.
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

    print('Figures:')
    f1_dependence(panel)
    f2_ffi_re(panel)
    f3_re_mix(panel)
    f4_prices(panel)
    f5_multipliers(panel, S)
    f6_rolling(S)
    f7_cusum()
    f8_re_disp_vs_var(panel)

    print(f'\n{len(os.listdir(TAB))} tables in {TAB}')
    print(f'{len(os.listdir(FIG))} files in {FIG}')


if __name__ == '__main__':
    main()
