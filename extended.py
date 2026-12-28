# SPDX-License-Identifier: MIT
# Copyright (c) 2026 ACSL1 plaque contrast analysis contributors
"""Recalculate classification comparisons and inflammatory associations from CSV files."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from itertools import product
from math import fsum, isfinite, log2
from pathlib import Path
from statistics import mean

STUDIES = ('Bashore', 'Alsaigh', 'Dib', 'Barcia_Duran')
POPS = ('mono', 'macro')
METHODS = ('source', 'marker', 'transfer')


def require(condition, message):
    if not condition:
        raise ValueError(message)


def real(x):
    y = float(x)
    require(isfinite(y), 'Nonfinite number')
    return y


def table(folder, name, n, fields):
    with (folder/(name+'.csv')).open(encoding='utf-8-sig', newline='') as f:
        rows = list(csv.DictReader(f))
    require(len(rows) == n, name+' row count')
    keys = set()
    for row in rows:
        require(None not in row and None not in row.values(), name+' row width')
        key = tuple(row[k] for k in fields.split())
        require(key not in keys and all(key), name+' duplicate or missing key')
        keys.add(key)
        if 'study' in row:
            require(row['study'] in STUDIES, name+' study')
        if 'population' in row:
            require(row['population'] in POPS, name+' population')
    return rows


def flip(v):
    if len(v) != 4:
        return None
    return sum(abs(fsum(x*y for x, y in zip(s, v))) >= abs(fsum(v))-1e-12
               for s in product((-1, 1), repeat=4))/16


def adjust(rows):
    # Untestable comparisons count toward family size with p=1.
    def p(k):
        return 1.0 if rows[k]['p'] is None else rows[k]['p']
    order = sorted(rows, key=p)
    cap = 1.
    for i in range(len(order), 0, -1):
        key = order[i-1]
        cap = min(cap, p(key)*len(order)/i)
        rows[key]['q'] = cap if rows[key]['p'] is not None else None
    return rows


def classifications(folder):
    rows = table(folder, 'transfer', 33, 'unit')
    eligible = [r for r in rows if r['eligible'] == 'True']
    require(len(eligible) == 32 and all((r['transfer_delta'] != '') ==
            (r['eligible'] == 'True') for r in rows), 'Transfer eligibility')
    a = [real(r['source_delta']) for r in eligible]
    b = [real(r['transfer_delta']) for r in eligible]
    groups = table(folder, 'marker_detection', 4, 'source transfer')
    require(sum(int(r['cells']) for r in groups) == 36633, 'Cell count')
    result = dict(n=len(b), concordant=sum(x*y > 0 for x, y in zip(a, b)),
                  positive=sum(y > 0 for y in b), before=mean(a), after=mean(b),
                  switched=sum(int(r['cells']) for r in groups if r['source'] != r['transfer']))
    units = {r['unit']: r['study'] for r in rows}
    values = table(folder, 'shared', 81, 'method unit')
    ref = {r['unit']: r for r in table(folder, 'fixed', 27, 'unit')}
    base = {}
    for r in values:
        key = r['unit']
        require(key in ref and units[key] == r['study'], 'Record mismatch')
        require(base.setdefault(key, r['cells']) == r['cells'], 'Shared cell total')
        for p in POPS:
            require(0 < real(r[p+'_weight']) <= 1 and 0 <= real(r[p+'_cpm']) <= 1e6,
                    'Invalid weight or CPM')
        r['delta'] = log2((1+real(r['mono_cpm']))/(1+real(r['macro_cpm'])))
        if r['method'] != 'transfer':
            require(abs(r['delta']-real(ref[key][r['method']+'_delta'])) < 1e-9, 'Contrast mismatch')
    def summarize(group):
        first, pool = [], []
        for pop in POPS:
            w = [real(r[pop+'_weight']) for r in group]
            cpm = [real(r[pop+'_cpm']) for r in group]
            first.append(log2(1+mean(cpm)))
            pool.append(log2(1+fsum(x*y for x,y in zip(cpm,w))/fsum(w)))
        means = [mean(r['delta'] for r in group if r['study'] == s)
                 for s in STUDIES if any(r['study'] == s for r in group)]
        return dict(n=len(group), cells=sum(int(r['cells']) for r in group),
                    positive=sum(r['delta'] > 0 for r in group),
                    mean=mean(r['delta'] for r in group), study_mean=mean(means),
                    cpm_first=first[0]-first[1], pooled=pool[0]-pool[1])
    shared = {}
    for method in METHODS:
        g = [r for r in values if r['method'] == method]
        require(len(g) == 27 and sum(int(r['cells']) for r in g) == 28600, 'Shared pool')
        for pop in POPS:
            require(abs(fsum(real(r[pop+'_weight']) for r in g)-1)<1e-9, 'RNA weights')
        shared[method] = {'all':summarize(g), 'delta':{r['unit']:r['delta'] for r in g}}
        for field, keys in [('study', STUDIES), ('unit', sorted(ref))]:
            shared[method][field] = {k:summarize([r for r in g if r[field]!=k]) for k in keys}
    return result, shared


def study_tests(rows, keys, family=False):
    out = {}
    for r in rows:
        key = '/'.join(r[k] for k in keys)
        z = out.setdefault(key, dict(n=0, positive=0, effects={}))
        n = int(r['records'])
        require(0 <= int(r['positive']) <= n, 'Counts')
        if n:
            v = real(r['target_r'])-real(r['comparator_r']) if family else real(r['mean_r'])
            z['effects'][r['study']] = v
            z['n'] += n
            z['positive'] += int(r['positive'])
    for z in out.values():
        v = list(z['effects'].values())
        z.update(mean=mean(v) if v else None, studies=len(v), p=flip(v))
    return adjust(out)


def mediator_tests(folder):
    rows = table(folder, 'mediators', 352, 'study population program plus_I143')
    tests = study_tests([r for r in rows if r['program'] in ('PG','LT','PLA2G4A')],
                        ['population','program','plus_I143'])
    require(len(tests) == 12, 'Mediator family')
    values = defaultdict(list)
    for r in table(folder, 'matched', 31968, 'study population program plus_I143 draw'):
        key = '/'.join(r[k] for k in ('population','program','plus_I143'))
        values[key, r['study']].append(real(r['mean_r']))
    out = {}
    for (key, study), v in values.items():
        require(len(v) == 999, 'Matched set size')
        y = tests[key]['effects'][study]
        tail = min(sum(x >= y-1e-10 for x in v), sum(x <= y+1e-10 for x in v))
        out[key+'/'+study] = dict(observed=y, p=min(1., 2*(tail+1)/1000))
    require(len(out) == 32, 'Matched family')
    return tests, adjust(out)


def inflammation(folder):
    rows = table(folder, 'contributions', 1144, 'population component study')
    summary = table(folder, 'scores', 8, 'population study')
    output = {}
    recurring = []
    for pop in POPS:
        data = defaultdict(dict)
        for r in rows:
            if r['population'] == pop:
                data[r['component']][r['study']] = real(r['value'])
        require(len(data)==143 and all(len(v)==4 for v in data.values()), 'Incomplete score')
        folds, hits = {}, Counter()
        for s in STUDIES:
            def training(g):
                return mean(v for t,v in data[g].items() if t!=s)
            top = sorted(data, key=training, reverse=True)[:15]
            hits.update(top)
            a = next(r for r in summary if r['population']==pop and r['study']==s)
            full = fsum(v[s] for v in data.values())
            require(abs(full-real(a['full'])) < 1e-9, 'Contribution sum')
            part = fsum(data[g][s] for g in top)
            folds[s] = dict(n=int(a['records']), full=full, selected=top, leading=part,
                            other=full-part, remaining_r=real(a['remaining']))
        def avg(k):
            return mean(f[k] for f in folds.values())
        output[pop] = dict(folds=folds, full=avg('full'), fraction=avg('leading')/avg('full'),
                           remaining_r=avg('remaining_r'), selections=dict(hits))
        recurring.append({g for g,n in hits.items() if n>=3})
    output['recurrent'] = sorted(set.intersection(*recurring))
    return output


def analyze(folder):
    transfer, shared = classifications(folder)
    family = study_tests(table(folder, 'family', 32, 'population comparator study'),
                         ['population','comparator'], True)
    require(len(family)==8, 'Family size')
    lipids, matched = mediator_tests(folder)
    return dict(transfer=transfer, shared=shared, family=family, mediators=lipids,
                matched=matched, inflammation=inflammation(folder))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data', nargs='?', type=Path, default=Path(__file__).resolve().parent)
    parser.add_argument('--out', type=Path)
    args = parser.parse_args()
    report = json.dumps(analyze(args.data), indent=2, allow_nan=False)
    if args.out:
        with args.out.open('x', encoding='utf8') as f:
            f.write(report+'\n')
    else:
        print(report)
