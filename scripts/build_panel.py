"""
Build the monthly analysis panel for:
  "Does Renewable Energy Development Reduce Fossil Fuel Import Dependence?
   Evidence from Taiwan's Energy Generation"

Reads the raw E-STAT / CBC / World Bank files under data/ and writes
output/panel_monthly_2000_2026.csv.

See report.md for variable definitions, unit conversions and known issues.
"""
import os
import numpy as np
import pandas as pd

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
D = os.path.join(ROOT, 'data') + os.sep
OUT = os.path.join(ROOT, 'output') + os.sep
os.makedirs(OUT, exist_ok=True)

SAMPLE_START, SAMPLE_END = '2000-01', '2026-01'
PF_BASE = '2015-12'      # Divisia fuel-price index base period (= 100)
GJ_PER_MMBTU = 1.055056  # unit conversion for the LNG cost share

# Gross calorific values used to put coal / oil / LNG on a common energy basis.
# Source (coal, crude oil): 經濟部能源署《能源產品單位熱值表》(自113年起),
# data/HEATVALUE/m_能源產品單位熱值.pdf -- net calorific values in kcal, converted
# to GJ with the IT calorie (1 kcal = 4.1868e-6 GJ; consistent with the table's
# own footnote "1 kg oil equivalent = 10,000 kcal" = 41.868 GJ/t, the IEA toe
# convention). Crude oil is quoted per litre in the source and converted to GJ
# per barrel with 1 bbl = 158.987294928 L.
#   steam  <- 煙煤-燃料煤 進口 發電業     5,846 kcal/kg  (power-sector steam coal, exact match)
#   subbit <- 亞煙煤(發電業)              4,710 kcal/kg
#   coking <- 煙煤-煉焦煤 進口 鋼鐵業     7,010 kcal/kg  (only steel-industry value given)
#   anthra <- 無煙煤(其他)                7,415 kcal/kg  (anthracite imports are a
#             residual <0.2% of FFI and are not steel-tied, see report.md §3.1)
#
# LNG is NOT from this table: the source only gives 進口液化天然氣 8,710 kcal per
# cubic metre of regasified gas, i.e. a volume basis, while lng_t here is the
# imported LNG mass (tonnes). Converting tonnes of liquid LNG to cubic metres of
# gas needs a regasification factor this table does not provide, so LNG keeps
# the international mass-basis convention (~52 GJ/t, within the standard
# 48-54 GJ/t HHV range for LNG). See report.md §5.1 for the open item.
GJ = {'steam': 24.4760, 'subbit': 19.7198, 'coking': 29.3495, 'anthra': 31.0451,
      'oil_bbl': 5.7332, 'lng': 52.0}
GJ_LNG_KM3 = 36.4670     # regasified LNG, 8,710 kcal/m3 (official table), GJ per 1,000 m3


def to_period(s):
    """'2000-01' or '2000/01' -> monthly PeriodIndex."""
    d = pd.to_datetime(s.astype(str).str.replace('/', '-'), format='%Y-%m')
    return pd.PeriodIndex(d, freq='M')


def two_row_cols(raw, r0, r1):
    """Flatten a 2-level E-STAT header (row r0 = group, row r1 = sub) to 'group|sub'."""
    cols, cur = [], ''
    for a, b in zip(raw.iloc[r0].tolist(), raw.iloc[r1].tolist()):
        if isinstance(a, str) and a.strip():
            cur = a.strip()
        cols.append(f'{cur}|{str(b).strip()}')
    return cols


def num(s):
    return pd.to_numeric(s, errors='coerce')


# ---- FFI: coal, by coal type (2 header rows) ----
raw = pd.read_excel(D + 'FFI/Countries of Origin of Coal.xlsx', header=None)
cols = two_row_cols(raw, 4, 5)
df = raw.iloc[6:].copy()
df.columns = cols
coal = pd.DataFrame({
    'ym': to_period(df[cols[0]]),
    'coal_total_t': num(df['Coal|Total']),
    'coking_t': num(df['Bituminous Coal-Coking Coal|Total']),
    'steam_t': num(df['Bituminous Coal-Steam Coal|Total']),
    'subbit_t': num(df['Sub-bituminous Coal|Total']),
    'anthra_t': num(df['Anthracite|Total']),
}).set_index('ym')

# ---- FFI: crude oil / LNG (1 header row) ----
raw = pd.read_excel(D + 'FFI/Countries of Origin of Crude Oil.xlsx', header=None)
df = raw.iloc[5:].copy()
df.columns = raw.iloc[4].tolist()
oil = pd.DataFrame({'ym': to_period(df['Date']),
                    'oil_kbbl': num(df['Total'])}).set_index('ym')

raw = pd.read_excel(D + 'FFI/Countries of Origin of LNG.xlsx', header=None)
df = raw.iloc[5:].copy()
df.columns = raw.iloc[4].tolist()
lng = pd.DataFrame({'ym': to_period(df['Date']),
                    'lng_t': num(df['Total'])}).set_index('ym')

# ---- NUC (2 header rows) ----
raw = pd.read_excel(D + 'NUC/Nuclear Power Generation.xlsx', header=None)
cols = two_row_cols(raw, 4, 5)
df = raw.iloc[6:].copy()
df.columns = cols
nuc = pd.DataFrame({'ym': to_period(df[cols[0]]),
                    'nuc_mwh': num(df['Nationwide|Nuclear'])}).set_index('ym')

# ---- RE ----
# Column hierarchy in the source file (verified by identity checks):
#   Total = Hydro + Geothermal + Solar PV + Wind + Biomass + Waste
#   Wind  = Onshore + Offshore   (sub-items, not read here)
#   Biomass = Solid + Biogas     (sub-items, not read here)
# Waste is a SIBLING of Biomass, not a child. Missing it before this fix
# excluded ~41% of dispatchable RE from re_disp (see issue #1).
raw = pd.read_excel(D + 'RE/Renewable Energy Electricity Generation.xlsx', header=None)
df = raw.iloc[5:].copy()
df.columns = raw.iloc[4].tolist()
re_ = pd.DataFrame({
    'ym': to_period(df['Date']),
    're_mwh': num(df['Total']),
    'hydro': num(df['Hydro']),
    'geothermal': num(df['Geothermal']),
    'solar': num(df['Solar PV']),
    'wind': num(df['Wind']),
    'biomass': num(df['Biomass']),
    'waste': num(df['Waste']),
}).set_index('ym')

# ---- EC: two files spliced at 2017-12 / 2018-01 ----
def load_ec(path):
    raw = pd.read_excel(path, header=None)
    df = raw.iloc[5:].copy()
    df.columns = raw.iloc[4].tolist()
    return pd.DataFrame({'ym': to_period(df['Date']),
                         'ec_mwh': num(df['Grand Total']),
                         'ec_ind': num(df['Industrial Sector'])}).set_index('ym')


ec = pd.concat([load_ec(D + 'EC/Electricity Consumption_before 2017.xlsx'),
                load_ec(D + 'EC/Electricity Consumption_after 2018.xlsx')]).sort_index()

# ---- ER: CBC BP01M01, monthly average NTD/USD ----
er = pd.read_csv(D + 'ER/BP01M01.csv', encoding='utf-8-sig')
er.columns = ['period', 'usd_twd']
er['ym'] = pd.PeriodIndex(
    pd.to_datetime(er['period'].str.replace('M', '-'), format='%Y-%m'), freq='M')
er = er.set_index('ym')[['usd_twd']].astype(float)

# ---- PF: World Bank Pink Sheet benchmark fuel prices ----
# Asia/Taiwan-relevant series only (see report.md §2.6 and §3.8): Newcastle coal,
# Japan cif LNG, Dubai crude. Deliberately NOT Henry Hub or WTI.
raw = pd.read_excel(D + 'PRICE/CMO-Historical-Data-Monthly.xlsx',
                    'Monthly Prices', header=None)
PINK_COLS = {'p_coal': 'Coal, Australian',          # USD/mt,     f.o.b. Newcastle 6000 kcal/kg
             'p_lng': 'Liquefied natural gas, Japan',  # USD/mmbtu, import price cif
             'p_oil': 'Crude oil, Dubai'}           # USD/bbl,    Dubai Fateh 32 API
hdr = raw.iloc[4].tolist()
df = raw.iloc[6:].copy()
df = df[df[0].astype(str).str.match(r'^\d{4}M\d{2}$')]
pf = pd.DataFrame({'ym': pd.PeriodIndex(
    pd.to_datetime(df[0].astype(str).str.replace('M', '-'), format='%Y-%m'), freq='M')})
for out_name, label in PINK_COLS.items():
    if label not in hdr:
        raise KeyError(f'Pink Sheet column not found: {label!r}')
    pf[out_name] = num(df[hdr.index(label)]).values
pf = pf.set_index('ym')

# ---- Energy Indicators (descriptive use only -- see report.md §2.7) ----
raw = pd.read_excel(D + 'IND/Energy Indicators.xlsx', header=None)
df = raw.iloc[5:].copy()
ind = pd.DataFrame({'ym': to_period(df[0]),
                    'dep_pct': num(df[1]),        # Imported Energy / Energy Supply (%)
                    'valshare_pct': num(df[2])    # Value of Energy Imports / Total Imports (%)
                    }).set_index('ym')

# ---- FUEL: fuel burned for power generation (scripts/fetch_fuel.py) ----
# Same fuels as ffi_pwr_TJ, but consumption instead of imports. LNG is reported
# by volume here, so the official calorific value applies directly.
def load_fuel(name, tag):
    f = pd.read_csv(D + 'FUEL/' + name, encoding='utf-8-sig')
    f = f.set_index(pd.PeriodIndex(f.pop('ym'), freq='M'))
    return pd.DataFrame({
        f'fuel_{tag}_TJ': (f['煙煤-燃料煤 (公噸)'] * GJ['steam'] + f['亞煙煤 (公噸)'] * GJ['subbit']
                           + f['進口液化天然氣 (千立方公尺)'] * GJ_LNG_KM3) / 1000.0,
        f'fuel_{tag}_toe': f['總計 (公噸油當量)']})      # all fuels, official conversion


fuel = load_fuel('fuel_power_industry.csv', 'pwr').join(
    load_fuel('fuel_nationwide.csv', 'nat'))

# ---- merge + derived variables ----
panel = coal.join([oil, lng, nuc, re_, ec, er, pf, ind, fuel], how='outer')
panel = panel.loc[SAMPLE_START:SAMPLE_END]

panel['ffi_all_TJ'] = (panel.steam_t * GJ['steam'] + panel.subbit_t * GJ['subbit']
                       + panel.coking_t * GJ['coking'] + panel.anthra_t * GJ['anthra']
                       + panel.oil_kbbl * 1000 * GJ['oil_bbl']
                       + panel.lng_t * GJ['lng']) / 1000.0
panel['ffi_pwr_TJ'] = (panel.steam_t * GJ['steam'] + panel.subbit_t * GJ['subbit']
                       + panel.lng_t * GJ['lng']) / 1000.0

# Dispatchable = weather/policy-insensitive baseload: hydro (climate-driven but
# reservoir-buffered), biomass (fuel-buffered), waste (municipal incinerators,
# continuous), geothermal (baseload, ~0.1% share). Variable = solar + wind.
# With this partition re_disp + re_var == re_mwh exactly.
panel['re_disp'] = (panel.hydro + panel.biomass
                    + panel.waste + panel.geothermal)  # dispatchable renewables
panel['re_var'] = panel.solar + panel.wind             # variable renewables
panel['nuc_share'] = panel.nuc_mwh / panel.ec_mwh    # ln-safe alternative to ln(NUC)


def divisia(prices, quantities, base=PF_BASE):
    """Tornqvist (discrete Divisia) chained price index, base period = 100.

    dln(PF_t) = sum_i [(w_it + w_i,t-1)/2] * dln(P_it),  w_it = cost share of fuel i.
    """
    value = pd.DataFrame({k: prices[k] * quantities[k] for k in prices})
    share = value.div(value.sum(axis=1), axis=0)
    wbar = (share + share.shift(1)) / 2.0
    dlnp = pd.DataFrame({k: np.log(prices[k]).diff() for k in prices})
    dln_index = (wbar * dlnp).sum(axis=1, min_count=len(prices))
    idx = np.exp(dln_index.fillna(0.0).cumsum())
    return idx / idx.loc[base] * 100.0, share


# Quantities on the same basis as each Pink Sheet price quote.
q_coal_pwr = panel.steam_t + panel.subbit_t                      # metric tonnes
q_coal_all = panel.coal_total_t                                  # metric tonnes
q_lng = panel.lng_t * GJ['lng'] / GJ_PER_MMBTU                   # mmbtu
q_oil = panel.oil_kbbl * 1000.0                                  # barrels

panel['pf_index'], w_pwr = divisia(
    {'coal': panel.p_coal, 'lng': panel.p_lng},
    {'coal': q_coal_pwr, 'lng': q_lng})
panel['pf_index_all'], _ = divisia(
    {'coal': panel.p_coal, 'lng': panel.p_lng, 'oil': panel.p_oil},
    {'coal': q_coal_all, 'lng': q_lng, 'oil': q_oil})
panel['w_coal'] = w_pwr['coal']      # FFI_power cost shares, for the index audit
panel['w_lng'] = w_pwr['lng']

order = ['coal_total_t', 'coking_t', 'steam_t', 'subbit_t', 'anthra_t',
         'oil_kbbl', 'lng_t', 'ffi_all_TJ', 'ffi_pwr_TJ',
         're_mwh', 'hydro', 'geothermal', 'solar', 'wind', 'biomass', 'waste',
         're_disp', 're_var',
         'ec_mwh', 'ec_ind', 'nuc_mwh', 'nuc_share', 'usd_twd',
         'p_coal', 'p_lng', 'p_oil', 'pf_index', 'pf_index_all', 'w_coal', 'w_lng',
         'dep_pct', 'valshare_pct',
         'fuel_pwr_TJ', 'fuel_pwr_toe', 'fuel_nat_TJ', 'fuel_nat_toe']
panel = panel[order]
panel.to_csv(OUT + 'panel_monthly_2000_2026.csv')

print(f'panel {panel.index.min()} ~ {panel.index.max()}  n={len(panel)}')
print(f'{"variable":14s} {"n":>4s}  {"range":22s} {"zeros":>6s} {"NaN":>5s}')
for c in panel.columns:
    s = panel[c].dropna()
    print(f'{c:14s} {len(s):4d}  {str(s.index.min())}~{str(s.index.max()):9s} '
          f'{int((s == 0).sum()):6d} {int(panel[c].isna().sum()):5d}')

full = pd.period_range(SAMPLE_START, SAMPLE_END, freq='M')
gaps = sorted(set(full) - set(panel.index))
print('\nmonth gaps vs full range:', gaps if gaps else 'none')
print('written ->', OUT + 'panel_monthly_2000_2026.csv')
