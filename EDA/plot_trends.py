"""
Explore NSTC energy panel — plot every raw series with seaborn to understand
the context before doing econometrics.

Reads the pre-built panel from ../output/panel_monthly_2000_2026.csv
(produced by scripts/build_panel.py). Writes PNGs to ./figures/.

Run from repo root:
    python3 EDA/plot_trends.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import seaborn as sns

HERE = Path(__file__).parent
PANEL = HERE.parent / 'output' / 'panel_monthly_2000_2026.csv'
OUT = HERE / 'figures'
OUT.mkdir(exist_ok=True)

sns.set_theme(style='whitegrid', context='notebook', palette='deep')
plt.rcParams['figure.dpi'] = 110
plt.rcParams['savefig.dpi'] = 150
plt.rcParams['savefig.bbox'] = 'tight'
plt.rcParams['axes.titleweight'] = 'bold'
plt.rcParams['font.family'] = ['Helvetica', 'Arial', 'DejaVu Sans']

TRANSITION_START = pd.Timestamp('2016-01-01')
BREAK_2022 = pd.Timestamp('2022-11-01')
XMIN = pd.Timestamp('2000-01-01')
XMAX = pd.Timestamp('2026-02-01')


def load_panel():
    df = pd.read_csv(PANEL)
    df['date'] = pd.PeriodIndex(df.iloc[:, 0], freq='M').to_timestamp()
    return df.set_index('date').drop(columns=df.columns[0])


def annotate_regime(ax):
    """Shade the 2016+ transition sample and mark the 2022-11 break."""
    ax.axvspan(TRANSITION_START, XMAX, alpha=0.06, color='steelblue',
               zorder=0, label='_nolegend_')
    ax.axvline(BREAK_2022, ls='--', lw=0.8, color='crimson', alpha=0.6)
    for line in ax.get_lines():
        line.set_linewidth(1.6)


def save(fig, name):
    path = OUT / name
    fig.savefig(path)
    plt.close(fig)
    print(f'  wrote {path.name}')


def fmt_axis(ax, ylabel):
    ax.set_xlabel('')
    ax.set_ylabel(ylabel)
    ax.set_xlim(XMIN, XMAX)
    ax.xaxis.set_major_locator(mdates.YearLocator(2))
    ax.xaxis.set_major_formatter(mdates.DateFormatter('%Y'))


# ============================================================================
# 1. FFI — raw physical quantities per fuel (tonnes / kbbl)
# ============================================================================
def plot_ffi_physical(df):
    fig, axes = plt.subplots(3, 1, figsize=(11, 9), sharex=True)
    # (a) coal by type
    coal = df[['steam_t', 'subbit_t', 'coking_t', 'anthra_t']].rename(
        columns={'steam_t': 'Steam (power)', 'subbit_t': 'Sub-bituminous (power)',
                 'coking_t': 'Coking (steel)', 'anthra_t': 'Anthracite'}) / 1e6
    for c in coal.columns:
        axes[0].plot(coal.index, coal[c], label=c)
    axes[0].set_title('Coal imports by type')
    axes[0].legend(loc='upper left', ncol=2, fontsize=9)
    fmt_axis(axes[0], 'Million tonnes / month')
    annotate_regime(axes[0])

    # (b) crude oil
    axes[1].plot(df.index, df['oil_kbbl'] / 1e3, color='darkslategray')
    axes[1].set_title('Crude oil imports')
    fmt_axis(axes[1], 'Million barrels / month')
    annotate_regime(axes[1])

    # (c) LNG
    axes[2].plot(df.index, df['lng_t'] / 1e6, color='indianred')
    axes[2].set_title('LNG imports')
    fmt_axis(axes[2], 'Million tonnes / month')
    annotate_regime(axes[2])

    fig.suptitle('Fossil fuel imports — raw physical quantities',
                 fontsize=13, y=1.00)
    save(fig, '01_ffi_physical.png')


# ============================================================================
# 2. FFI — energy-equivalent aggregates (TJ)
# ============================================================================
def plot_ffi_energy(df):
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(df.index, df['ffi_all_TJ'] / 1e3, label='FFI_all (all fossil imports)',
            color='#555555', lw=1.6)
    ax.plot(df.index, df['ffi_pwr_TJ'] / 1e3, label='FFI_power (steam+subbit+LNG)',
            color='#c0392b', lw=1.6)
    ax.set_title('Fossil fuel imports in common energy units')
    ax.legend(loc='upper left')
    fmt_axis(ax, 'PJ / month')
    annotate_regime(ax)
    save(fig, '02_ffi_energy_TJ.png')


# ============================================================================
# 3. FFI — composition share (stacked)
# ============================================================================
def plot_ffi_composition(df):
    comp = pd.DataFrame({
        'Steam coal': df['steam_t'] * 24.4760,
        'Sub-bituminous': df['subbit_t'] * 19.7198,
        'Coking coal': df['coking_t'] * 29.3495,
        'Anthracite': df['anthra_t'] * 31.0451,
        'Crude oil': df['oil_kbbl'] * 1000 * 5.7332,
        'LNG': df['lng_t'] * 52.0,
    }) / 1e3  # GJ -> TJ; then treat as PJ/1e3 -> keep GJ scale for share
    share = comp.div(comp.sum(axis=1), axis=0) * 100
    share_smooth = share.rolling(12, center=True, min_periods=6).mean()

    fig, ax = plt.subplots(figsize=(11, 5))
    ax.stackplot(share_smooth.index, share_smooth.T.values,
                 labels=share_smooth.columns, alpha=0.85)
    ax.set_title('Composition of fossil-fuel imports by energy '
                 '(12-mo mean, energy shares)')
    ax.legend(loc='upper right', ncol=3, fontsize=9)
    fmt_axis(ax, 'Share of total imported energy (%)')
    ax.set_ylim(0, 100)
    ax.set_xlim(XMIN, XMAX)
    ax.axvline(BREAK_2022, ls='--', lw=0.8, color='crimson', alpha=0.6)
    save(fig, '03_ffi_composition.png')


# ============================================================================
# 4. RE — mix over time
# ============================================================================
def plot_re_mix(df):
    re_cols = ['hydro', 'solar', 'wind', 'biomass']
    re_gwh = df[re_cols] / 1e3
    re_gwh.columns = ['Hydro', 'Solar PV', 'Wind', 'Biomass']

    fig, axes = plt.subplots(2, 1, figsize=(11, 8), sharex=True)
    for c in re_gwh.columns:
        axes[0].plot(re_gwh.index, re_gwh[c], label=c)
    axes[0].set_title('Renewable generation by technology')
    axes[0].legend(loc='upper left')
    fmt_axis(axes[0], 'GWh / month')
    annotate_regime(axes[0])

    share = re_gwh.div(re_gwh.sum(axis=1), axis=0) * 100
    share_smooth = share.rolling(12, center=True, min_periods=6).mean()
    axes[1].stackplot(share_smooth.index, share_smooth.T.values,
                      labels=share_smooth.columns, alpha=0.85)
    axes[1].set_title('Renewable mix — share by technology (12-mo mean)')
    axes[1].legend(loc='center left', bbox_to_anchor=(1.01, 0.5), fontsize=9)
    fmt_axis(axes[1], 'Share (%)')
    axes[1].set_ylim(0, 100)

    save(fig, '04_re_mix.png')


def plot_re_disp_var(df):
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(df.index, df['re_disp'] / 1e3, label='Dispatchable (hydro + biomass)',
            color='seagreen')
    ax.plot(df.index, df['re_var'] / 1e3, label='Variable (solar + wind)',
            color='goldenrod')
    ax.set_title('Dispatchable vs. variable renewables '
                 '(the M4 decomposition)')
    ax.legend(loc='upper left')
    fmt_axis(ax, 'GWh / month')
    annotate_regime(ax)
    save(fig, '05_re_disp_vs_var.png')


# ============================================================================
# 5. Nuclear — level + share
# ============================================================================
def plot_nuclear(df):
    fig, axes = plt.subplots(2, 1, figsize=(11, 7), sharex=True)
    axes[0].plot(df.index, df['nuc_mwh'] / 1e3, color='#8e44ad')
    axes[0].set_title('Nuclear generation')
    fmt_axis(axes[0], 'GWh / month')
    annotate_regime(axes[0])

    axes[1].plot(df.index, df['nuc_share'] * 100, color='#8e44ad')
    axes[1].set_title('Nuclear share of electricity consumption')
    fmt_axis(axes[1], 'Share of EC (%)')
    annotate_regime(axes[1])
    save(fig, '06_nuclear.png')


# ============================================================================
# 6. Electricity consumption — total + industrial
# ============================================================================
def plot_ec(df):
    fig, ax = plt.subplots(figsize=(11, 5))
    ax.plot(df.index, df['ec_mwh'] / 1e6, label='Grand total', color='navy')
    ax.plot(df.index, df['ec_ind'] / 1e6, label='Industrial sector',
            color='steelblue')
    ax.set_title('Electricity consumption '
                 '(splice at 2017-12 / 2018-01 for Grand Total & Industrial)')
    ax.legend(loc='upper left')
    ax.axvline(pd.Timestamp('2018-01-01'), ls=':', color='gray', lw=0.9)
    ax.text(pd.Timestamp('2018-02-01'), ax.get_ylim()[1] * 0.05,
            ' file splice', color='gray', fontsize=8)
    fmt_axis(ax, 'TWh / month')
    annotate_regime(ax)
    save(fig, '07_electricity_consumption.png')


# ============================================================================
# 7. Exchange rate
# ============================================================================
def plot_er(df):
    fig, ax = plt.subplots(figsize=(11, 4.5))
    ax.plot(df.index, df['usd_twd'], color='#2c3e50')
    ax.set_title('NTD / USD monthly average (CBC BP01M01)')
    fmt_axis(ax, 'NTD per USD')
    annotate_regime(ax)
    save(fig, '08_exchange_rate.png')


# ============================================================================
# 8. International fuel prices + Divisia index
# ============================================================================
def plot_prices(df):
    fig, axes = plt.subplots(2, 1, figsize=(11, 8), sharex=True)

    # Panel A — three raw benchmark series (each on own scale via z-scores
    # would hide magnitudes; keep in original units and use twin axes sparingly).
    # Simpler: plot as index=100 at 2016-01 so shapes are comparable.
    # .loc['2016-01', ...] returns a 1xN DataFrame (partial string slice); div
    # would then align by row index and blank out everything except that one
    # month. Extract as a Series so the division broadcasts column-wise.
    base = df.loc['2016-01-01', ['p_coal', 'p_lng', 'p_oil']]
    idx = df[['p_coal', 'p_lng', 'p_oil']].div(base) * 100
    idx.columns = ['Coal, Newcastle', 'LNG, Japan cif', 'Crude oil, Dubai']
    for c in idx.columns:
        axes[0].plot(idx.index, idx[c], label=c)
    axes[0].set_title('International benchmark fuel prices '
                      '(rebased 2016-01 = 100)')
    axes[0].legend(loc='upper left')
    fmt_axis(axes[0], 'Index (2016-01 = 100)')
    annotate_regime(axes[0])

    # Panel B — Divisia composite (as constructed in the pipeline)
    axes[1].plot(df.index, df['pf_index'], color='#c0392b',
                 label='PF (Divisia, coal + LNG)  — power sector')
    axes[1].plot(df.index, df['pf_index_all'], color='#7f8c8d',
                 label='PF_all (Divisia, coal + LNG + oil)', alpha=0.85)
    axes[1].set_title('Divisia fuel-price index (2015-12 = 100)')
    axes[1].legend(loc='upper left')
    fmt_axis(axes[1], 'Index (2015-12 = 100)')
    annotate_regime(axes[1])

    save(fig, '09_prices.png')


# ============================================================================
# 9. Import-dependence indicator (descriptive only)
# ============================================================================
def plot_dependence(df):
    fig, ax = plt.subplots(figsize=(11, 4.5))
    ax.plot(df.index, df['dep_pct'], color='#16a085')
    ax.plot(df.index, df['dep_pct'].rolling(12, center=True).mean(),
            color='#0e6251', lw=2.2, label='12-mo mean')
    ax.set_title("Official import-dependence ratio "
                 '(⚠ not used as dependent variable — identity trap)')
    ax.legend(loc='lower left')
    fmt_axis(ax, 'Imported energy / Total supply (%)')
    ax.set_ylim(94, 99)
    annotate_regime(ax)
    save(fig, '10_dependence_ratio.png')


# ============================================================================
# 10. Cross-plot — FFI_power vs RE, split by regime
# ============================================================================
def plot_ffi_vs_re(df):
    d = df[['ffi_pwr_TJ', 're_mwh']].dropna().copy()
    d['regime'] = np.where(d.index < TRANSITION_START,
                           'Pre-2016', 'Transition (2016+)')
    fig, ax = plt.subplots(figsize=(8, 6))
    sns.scatterplot(data=d, x='re_mwh', y='ffi_pwr_TJ', hue='regime',
                    palette={'Pre-2016': '#95a5a6',
                             'Transition (2016+)': '#c0392b'},
                    ax=ax, s=28, alpha=0.75, edgecolor='white', linewidth=0.4)
    for r, sub in d.groupby('regime'):
        sns.regplot(data=sub, x='re_mwh', y='ffi_pwr_TJ', ax=ax,
                    scatter=False, color='#95a5a6' if r == 'Pre-2016' else '#c0392b',
                    line_kws={'lw': 1.5, 'ls': '--'})
    ax.set_xlabel('Renewable generation (MWh / month)')
    ax.set_ylabel('Power-sector fossil imports (TJ / month)')
    ax.set_title('FFI_power vs. RE — pre-2016 vs. transition sample')
    save(fig, '11_ffi_vs_re_scatter.png')


# ============================================================================
# 11. Seasonality heatmap — year x month, for the two headline series
# ============================================================================
def plot_seasonality(df):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.5))
    for ax, col, title, cmap in [
        (axes[0], 'ffi_pwr_TJ', 'FFI_power (TJ)', 'YlOrRd'),
        (axes[1], 're_mwh', 'Renewable generation (MWh)', 'YlGnBu')]:
        s = df[col].dropna()
        m = s.groupby([s.index.year, s.index.month]).mean().unstack()
        sns.heatmap(m, ax=ax, cmap=cmap, cbar_kws={'shrink': 0.8},
                    xticklabels=['J', 'F', 'M', 'A', 'M', 'J',
                                 'J', 'A', 'S', 'O', 'N', 'D'])
        ax.set_title(f'Seasonal pattern — {title}')
        ax.set_xlabel('Month'); ax.set_ylabel('Year')
    fig.tight_layout()
    save(fig, '12_seasonality_heatmap.png')


# ============================================================================
# 12. Correlation heatmap — core analysis variables (log-transformed where used)
# ============================================================================
def plot_corr(df):
    core = pd.DataFrame({
        'ln FFI_power': np.log(df['ffi_pwr_TJ']),
        'ln RE': np.log(df['re_mwh']),
        'ln RE_disp': np.log(df['re_disp'].replace(0, np.nan)),
        'ln RE_var': np.log(df['re_var'].replace(0, np.nan)),
        'ln EC': np.log(df['ec_mwh']),
        'NUC_share': df['nuc_share'],
        'ln ER': np.log(df['usd_twd']),
        'ln PF': np.log(df['pf_index']),
    })
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.5))
    for ax, sample, title in [(axes[0], core, 'Full sample'),
                              (axes[1], core.loc['2016':], 'Transition sample (2016+)')]:
        sns.heatmap(sample.corr(), ax=ax, cmap='RdBu_r', vmin=-1, vmax=1,
                    annot=True, fmt='.2f', square=True,
                    cbar_kws={'shrink': 0.75}, annot_kws={'size': 8})
        ax.set_title(title)
    fig.suptitle('Pairwise correlations of analysis variables', fontsize=13)
    fig.tight_layout()
    save(fig, '13_correlation_heatmap.png')


def main():
    print(f'reading panel: {PANEL}')
    df = load_panel()
    print(f'  {df.index.min().date()} → {df.index.max().date()}, n={len(df)}')
    print(f'writing figures to: {OUT}\n')

    plot_ffi_physical(df)
    plot_ffi_energy(df)
    plot_ffi_composition(df)
    plot_re_mix(df)
    plot_re_disp_var(df)
    plot_nuclear(df)
    plot_ec(df)
    plot_er(df)
    plot_prices(df)
    plot_dependence(df)
    plot_ffi_vs_re(df)
    plot_seasonality(df)
    plot_corr(df)

    print(f'\ndone. {len(list(OUT.glob("*.png")))} figures in {OUT}')


if __name__ == '__main__':
    main()
