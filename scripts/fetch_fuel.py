"""
Download monthly fuel consumption for power generation from the Energy
Administration's statistics database (E-STAT, 發電燃料耗用) into data/FUEL/.

The query page posts JSON to a public endpoint; this repeats that request, so
no browser is needed. Annual coal- and gas-fired generation by the same companies is
saved too, to check the heat rate assumed in run_specs.py. Rerunning extends the file when new months are published
and may pick up official revisions.

    python3 scripts/fetch_fuel.py
"""
import csv
import json
import os
import re
import urllib.request

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
API = 'https://ea01.moeaea.gov.tw/a0303/02/api/v1'
URL = API + '/electric-fuel-consumption'
# Source code -> file name. 'tm' is power companies (Taipower and IPPs); 'to' is
# nationwide, which adds autoproducers.
SECTORS = {'tm': 'fuel_power_industry.csv', 'to': 'fuel_nationwide.csv'}
FUELS = ['t', '1000', '1a20', '1a40', '1b10', '1500', '1b20', '9030', '2025', '2030', '2100',
         '2110', '2155', '2180', '3000', '3200', '3100']


def get(url, payload=None):
    req = urllib.request.Request(url, headers={'Content-Type': 'application/json'},
                                 data=json.dumps(payload).encode() if payload else None)
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)


def main():
    end = get(URL + '/opts')['minMaxRange']['max']           # ROC yyymm, e.g. 11510
    ey, em = divmod(end, 100)
    months = [(y, m) for y in range(89, ey + 1) for m in range(1, 13) if y < ey or m <= em]
    os.makedirs(os.path.join(ROOT, 'data', 'FUEL'), exist_ok=True)
    for code, name in SECTORS.items():
        d = get(URL, {'period': 'm', 'start_y': 89, 'start_q': 1, 'start_m': 1,
                      'end_y': ey, 'end_q': (em + 2) // 3, 'end_m': em, 'unit': 0,
                      'selection1': [code], 'selection2': FUELS})
        head = d['headers'][-1]
        assert d['success'] and len(d['data']) == len(months)
        assert d['sides'][0]['fields'] == [f'{y}年{m:02d}月' for y, m in months]
        assert len(head['fields']) == len(FUELS) == len(d['data'][0])
        with open(os.path.join(ROOT, 'data', 'FUEL', name), 'w', newline='',
                  encoding='utf-8-sig') as f:
            w = csv.writer(f)
            w.writerow(['ym'] + [f'{a} ({u})' for a, u in zip(head['fields'], head['units'])])
            for (y, m), row in zip(months, d['data']):
                w.writerow([f'{y + 1911}-{m:02d}'] + row)
        print(name, len(d['data']), 'months to', f'{ey + 1911}-{em:02d}')


    # Monthly bulletin table 3-02: rows labelled 'NN年' are full ROC years.
    g = get(API + '/zone/monthly/3/2')

    def annual(sheet, coal, gas):
        rows = g[sheet]
        label = next(iter(rows[0]))
        assert (rows[1][coal], rows[1][gas]) == ('燃煤', '燃氣')
        return {int(r[label][:-1]) + 1911: (r[coal], r[gas]) for r in rows[4:]
                if re.fullmatch(r'\d+年', str(r.get(label))) and coal in r and gas in r}
    tp, ipp = annual('台電', 'Column8', 'Column12'), annual('民營電廠', 'Column6', 'Column8')
    with open(os.path.join(ROOT, 'data', 'FUEL', 'thermal_generation_annual.csv'), 'w',
              newline='') as f:
        w = csv.writer(f)
        w.writerow(['year', 'coal_gwh', 'gas_gwh'])
        for y in sorted(set(tp) & set(ipp)):
            w.writerow([y, tp[y][0] + ipp[y][0], tp[y][1] + ipp[y][1]])
    print('thermal_generation_annual.csv', min(tp), 'to', max(tp))


if __name__ == '__main__':
    main()
