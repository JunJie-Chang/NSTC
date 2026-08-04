"""
Redraw the four context figures used in C802 proposal and main paper §1-§2
introduction, matching the F1-F8 seaborn/INK style.

Reads:  data/OWID/electricity-prod-by-source.csv
Writes: C802/{taiwan_electricity_production, world_energy_mix_2024,
              world_energy_mix_share_2024, world_energy_trend}.png

The four figure names match what main.tex and main_v2.tex already
\\includegraphics, so a re-run overrides the old OWID screenshots without
any LaTeX edits.

Run:
    python3 C802/plot_context_figures.py
"""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns

HERE = Path(__file__).parent
ROOT = HERE.parent
SRC = ROOT / 'data' / 'OWID' / 'electricity-prod-by-source.csv'
OUT = HERE

# --- style tokens copied from scripts/make_outputs.py so F1-F8 and the C802
# context figures render as one visual system.
INK = {'primary': '#0b0b0b', 'secondary': '#52514e', 'muted': '#898781',
       'grid': '#e1e0d9', 'axis': '#c3c2b7'}

# Nine-source palette. Fossils are warm/dark, non-fossils are cool/bright.
# Colors chosen to work in category legends AND stacked area (adjacent
# bands are always different hue families so the shape reads clearly).
COL = {
    'Coal':         '#2c2620',   # near-black, weightiest
    'Gas':          '#c95f2e',   # burnt orange
    'Oil':          '#7d3d1f',   # dark brown
    'Nuclear':      '#7d3c98',   # purple, unambiguously non-fossil
    'Hydro':        '#2a78d6',   # blue (paper SERIES[0])
    'Wind':         '#1baf7a',   # green (paper SERIES[2])
    'Solar':        '#eda100',   # yellow (paper SERIES[3])
    'Bioenergy':    '#6b8e23',   # olive
    'Other renewables': '#a8b5a0',  # muted grey-green
}

# Column mapping to human-readable names, ordered fossil -> non-fossil so
# the stacked area shows a heavy fossil base with a growing non-fossil top.
SOURCES = [
    ('coal_generation__twh_chart_electricity_prod_source_stacked', 'Coal'),
    ('gas_generation__twh_chart_electricity_prod_source_stacked',  'Gas'),
    ('oil_generation__twh_chart_electricity_prod_source_stacked',  'Oil'),
    ('nuclear_generation__twh_chart_electricity_prod_source_stacked', 'Nuclear'),
    ('hydro_generation__twh_chart_electricity_prod_source_stacked',   'Hydro'),
    ('wind_generation__twh_chart_electricity_prod_source_stacked',    'Wind'),
    ('solar_generation__twh_chart_electricity_prod_source_stacked',   'Solar'),
    ('bioenergy_generation__twh_chart_electricity_prod_source_stacked', 'Bioenergy'),
    ('other_renewables_excluding_bioenergy_generation__twh_chart_electricity_prod_source_stacked',
                                                                     'Other renewables'),
]

sns.set_theme(style='whitegrid', context='paper', rc={
    'font.size': 9, 'axes.labelsize': 9, 'axes.titlesize': 9.5,
    'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
    'figure.facecolor': 'white', 'axes.facecolor': 'white',
    'axes.edgecolor': INK['axis'], 'axes.linewidth': 0.7,
    'grid.color': INK['grid'], 'grid.linewidth': 0.6,
    'text.color': INK['primary'], 'axes.labelcolor': INK['secondary'],
    'xtick.color': INK['muted'], 'ytick.color': INK['muted'],
    'axes.spines.top': False, 'axes.spines.right': False,
    'figure.dpi': 150, 'savefig.bbox': 'tight', 'savefig.facecolor': 'white',
    'savefig.dpi': 300,
})


def legend(ax, **kw):
    lg = ax.legend(frameon=False, **kw)
    for txt in lg.get_texts():
        txt.set_color(INK['primary'])


def savefig(fig, name):
    path = OUT / f'{name}.png'
    fig.savefig(path)
    plt.close(fig)
    print(f'  wrote {path.relative_to(ROOT)}')


def load(entity):
    df = pd.read_csv(SRC)
    d = df[df['entity'] == entity].copy().sort_values('year')
    for col, _ in SOURCES:
        d[col] = pd.to_numeric(d[col], errors='coerce').fillna(0)
    return d


# ============================================================================
# 1. Taiwan electricity production by source
#    Two panels: 1985-latest trend + latest-year composition breakdown
# ============================================================================
def fig_taiwan(latest_year=2024):
    d = load('Taiwan')
    dt = d[d.year <= latest_year]

    fig, (ax_l, ax_r) = plt.subplots(1, 2, figsize=(11.2, 3.8),
                                     gridspec_kw={'width_ratios': [1.55, 1],
                                                  'wspace': 0.28})

    # Left panel: stacked area 1985-latest
    ax_l.stackplot(dt.year,
                   *[dt[col].values for col, _ in SOURCES],
                   labels=[name for _, name in SOURCES],
                   colors=[COL[name] for _, name in SOURCES],
                   edgecolor='white', lw=0.3)
    ax_l.set_title(f'Trend, 1985–{latest_year}',
                   color=INK['primary'], loc='left')
    ax_l.set_ylabel('TWh')
    ax_l.set_xlabel('')
    ax_l.set_xlim(1985, latest_year)
    ax_l.set_ylim(0, None)
    sns.despine(ax=ax_l)

    # Right panel: horizontal bar breakdown for latest year
    row = dt[dt.year == latest_year].iloc[0]
    items = [(name, row[col]) for col, name in SOURCES]
    items.sort(key=lambda x: x[1], reverse=True)
    names = [n for n, _ in items]
    values = [v for _, v in items]
    total = sum(values)

    bars = ax_r.barh(range(len(names)), values,
                     color=[COL[n] for n in names],
                     edgecolor='white', lw=0.5)
    ax_r.set_yticks(range(len(names)))
    ax_r.set_yticklabels(names)
    ax_r.invert_yaxis()
    ax_r.set_xlabel('TWh')
    ax_r.set_title(f'Composition, {latest_year}',
                   color=INK['primary'], loc='left')
    for bar, v in zip(bars, values):
        pct = v / total * 100
        ax_r.text(v + max(values) * 0.01, bar.get_y() + bar.get_height() / 2,
                  f'{v:.1f}  ({pct:.1f}%)', va='center', fontsize=7.5,
                  color=INK['secondary'])
    ax_r.set_xlim(0, max(values) * 1.30)
    sns.despine(ax=ax_r, left=True)
    ax_r.grid(axis='y', visible=False)

    # No shared legend: the right panel's y-axis already names every source
    # and colors are consistent across the two panels, so a shared legend
    # would just duplicate what the right panel already labels.

    fig.suptitle(f'Taiwan electricity production by source',
                 fontsize=10.5, color=INK['primary'],
                 x=0.02, y=1.00, ha='left', weight='bold')

    savefig(fig, 'taiwan_electricity_production')


# ============================================================================
# 2. World energy mix 2024 -- absolute TWh, horizontal bar sorted
# ============================================================================
def fig_world_mix_absolute(year=2024):
    d = load('World')
    row = d[d.year == year].iloc[0]
    items = [(name, row[col]) for col, name in SOURCES]
    items.sort(key=lambda x: x[1], reverse=True)
    names = [n for n, _ in items]
    values = [v for _, v in items]

    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    bars = ax.barh(range(len(names)), values,
                   color=[COL[n] for n in names], edgecolor='white', lw=0.5)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlabel('TWh')
    ax.set_title(f'Global electricity generation by source, {year}',
                 color=INK['primary'], loc='left')
    # Value labels at bar ends.
    for bar, v in zip(bars, values):
        ax.text(v + max(values) * 0.01, bar.get_y() + bar.get_height() / 2,
                f'{v:,.0f}', va='center', fontsize=8, color=INK['secondary'])
    ax.set_xlim(0, max(values) * 1.12)
    sns.despine(ax=ax, left=True)
    ax.grid(axis='y', visible=False)
    savefig(fig, 'world_energy_mix_2024')


# ============================================================================
# 3. World energy mix share 2024 -- percentage horizontal bar
# ============================================================================
def fig_world_mix_share(year=2024):
    d = load('World')
    row = d[d.year == year].iloc[0]
    items = [(name, row[col]) for col, name in SOURCES]
    total = sum(v for _, v in items)
    items = [(n, v / total * 100) for n, v in items]
    items.sort(key=lambda x: x[1], reverse=True)
    names = [n for n, _ in items]
    shares = [v for _, v in items]

    fig, ax = plt.subplots(figsize=(6.4, 3.4))
    bars = ax.barh(range(len(names)), shares,
                   color=[COL[n] for n in names], edgecolor='white', lw=0.5)
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(names)
    ax.invert_yaxis()
    ax.set_xlabel('Share of global electricity (%)')
    ax.set_title(f'Global electricity mix by share, {year}',
                 color=INK['primary'], loc='left')
    for bar, v in zip(bars, shares):
        ax.text(v + max(shares) * 0.01, bar.get_y() + bar.get_height() / 2,
                f'{v:.1f}%', va='center', fontsize=8, color=INK['secondary'])
    ax.set_xlim(0, max(shares) * 1.12)
    sns.despine(ax=ax, left=True)
    ax.grid(axis='y', visible=False)
    savefig(fig, 'world_energy_mix_share_2024')


# ============================================================================
# 4. World electricity production trend by source (stacked area 1985-2024)
# ============================================================================
def fig_world_trend(latest_year=2024):
    d = load('World')
    d = d[d.year <= latest_year]
    fig, ax = plt.subplots(figsize=(6.4, 3.6))
    ax.stackplot(d.year,
                 *[d[col].values for col, _ in SOURCES],
                 labels=[name for _, name in SOURCES],
                 colors=[COL[name] for _, name in SOURCES],
                 edgecolor='white', lw=0.3)
    ax.set_title(f'Global electricity production by source, 1985–{latest_year}',
                 color=INK['primary'], loc='left')
    ax.set_ylabel('TWh')
    ax.set_xlabel('')
    ax.set_xlim(1985, latest_year)
    ax.set_ylim(0, None)
    legend(ax, loc='upper left', ncol=3, bbox_to_anchor=(0, -0.10),
           columnspacing=1.0, handletextpad=0.4)
    sns.despine(ax=ax)
    savefig(fig, 'world_energy_trend')


def main():
    print(f'reading {SRC.relative_to(ROOT)}')
    print(f'writing figures to {OUT.relative_to(ROOT)}/\n')
    fig_taiwan()
    fig_world_mix_absolute()
    fig_world_mix_share()
    fig_world_trend()
    print('\ndone.')


if __name__ == '__main__':
    main()
