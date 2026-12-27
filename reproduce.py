# SPDX-License-Identifier: MIT
# Copyright (c) 2026 ACSL1 plaque contrast analysis contributors
"""Aggregate-level reproduction of paired ACSL1 analyses. Python 3.10+, no packages."""
from pathlib import Path
from math import log2, isfinite, sqrt, fsum
from statistics import mean, stdev
from itertools import product
from collections import Counter
import argparse, csv, json, re

SIZES = {'Bashore':17, 'Alsaigh':3, 'Dib':6, 'Barcia_Duran':7}
# 0.975 Student's t quantiles indexed by degrees of freedom
T = {16:2.1199052992210112, 2:4.302652729696142, 5:2.570581835636314, 6:2.4469118511449692}
COUNTS = ['mono_target','mono_total','mac_target','mac_total']
PRIMARY = ['unit','study','mono_cells','mac_cells'] + COUNTS
FIXED = ['unit','source_delta','marker_delta','mac_to_mono_only','mono_to_mac_only']
POOLED = ['label','cells'] + COUNTS

def require(condition, message):
    if not condition:
        raise ValueError(message)

def load(path, fields, n):
    with path.open(encoding='utf-8-sig', newline='') as handle:
        reader = csv.DictReader(handle)
        require(reader.fieldnames == fields, 'Unexpected columns in '+path.name)
        rows = list(reader)
    name = fields[0]
    require(len(rows)==n and len({r[name] for r in rows})==n, 'Unit count or duplicate key')
    for row in rows:
        require(None not in row and all(row.values()), 'Missing or extra field')
        if name=='label':
            require(row[name] in ('source','marker'),'Unknown label set')
        else:
            require(re.fullmatch(r'(B|AC|P|C)[0-9]{1,2}',row['unit']), 'Bad pair key')
        for key in fields:
            if key in ('unit','study','label'):
                continue
            value = float(row[key]) if key.endswith(('_only','_delta')) else int(row[key])
            require(isfinite(value) and (key.endswith(('_only','_delta')) or value>=0),'Invalid value')
            row[key] = value
    return rows

def contrast(totals):
    a,b,c,d = totals
    require(0<=a<=b and 0<=c<=d and min(b,d)>0,'Invalid pooled counts')
    return log2(1 + 1e6*a/b)-log2(1 + 1e6*c/d)

def exact(values):
    threshold = abs(fsum(values))-1e-11
    hits = sum(abs(fsum(x*s for x,s in zip(values,signs))) >= threshold
               for signs in product((-1,1),repeat=len(values)))
    return hits / (2**len(values))

def table_pairs(path):
    """Recover the four observed count columns from plain text of Table S2."""
    text = path.read_text(encoding='utf-8-sig').replace('−','-')
    token = r'([0-9]{1,3}(?:,[0-9]{3})+|[0-9]+)'
    pattern = r'(?<!\w)((?:B|AC|P|C)[0-9]{1,2})\s+' + (token+r'\s+')*4 + r'(-?[0-9]+\.[0-9]{3})(?![0-9])'
    rows = []
    labels = dict(zip(['B','AC','P','C'],SIZES))
    for key,m,a,b,d,v in re.findall(pattern,text):
        counts = [int(x.replace(',','')) for x in (m,b,a,d)]
        require(abs(contrast(counts)-float(v))<=0.000500001,'Printed contrast mismatch at '+key)
        rows.append(dict(unit=key,study=labels[key.rstrip('0123456789')],**dict(zip(COUNTS,counts))))
    require(len(rows)==33 and len({r['unit'] for r in rows})==33,'Expected all 33 rows of Table S2, once each')
    return rows

def analyze(folder, table=None):
    pairs = table_pairs(table) if table else load(folder/'paired.csv', PRIMARY, 33)
    fixed = None if table else load(folder/'fixed.csv', FIXED, 27)
    require(Counter(row['study'] for row in pairs)==SIZES,'Study counts')
    units = {}
    for row in pairs:
        key = row['unit']
        require(key.rstrip('0123456789')==dict(zip(SIZES,['B','AC','P','C']))[row['study']],'Study key')
        if not table:
            require(min(row['mono_cells'],row['mac_cells'])>=30,'Ineligible pair')
        a,b,c,d = [row[x] for x in COUNTS]
        val = contrast((a,b,c,d))
        require(a+c>0,'No target counts')
        units[key] = dict(study=row['study'],delta=val,mac_count_larger=c>a,
                          mono_target_share=a/(a+c),mono_total_share=b/(b+d))
    studies = {}
    for name,n in SIZES.items():
        v = [a['delta'] for a in units.values() if a['study']==name]
        radius = T[n-1]*stdev(v)/sqrt(n)
        studies[name] = dict(n=n,positive=sum(x>0 for x in v),mean=mean(v),
                             lo=mean(v)-radius,hi=mean(v)+radius,p=exact(v))
    sorted_names = sorted(studies, key=lambda k:studies[k]['p'])
    adj = 1.0
    for i in range(len(sorted_names),0,-1):
        rec = studies[sorted_names[i-1]]
        adj = min(adj,rec['p']*len(studies)/i)
        rec['q'] = adj
    v = [s['mean'] for s in studies.values()]
    U = list(units.values())
    primary = dict(mean=mean(x['delta'] for x in U),positive=sum(x['delta']>0 for x in U),
        mac_more=sum(x['mac_count_larger'] for x in U),
        discordant=sum(x['mac_count_larger'] and x['delta']>0 for x in U),
        study_equal=mean(v),four_study_p=exact(v),
        omit={k:mean(studies[j]['mean'] for j in studies if j!=k) for k in studies})
    if table:
        return dict(primary=primary, studies=studies, units=units)
    primary.update(mono_cells=sum(r['mono_cells'] for r in pairs),mac_cells=sum(r['mac_cells'] for r in pairs))
    pool = load(folder/'pooled.csv', POOLED, 2)
    totals = {r['label']:[r[c] for c in COUNTS] for r in pool}
    a,b = totals['source'], totals['marker']
    require(pool[0]['cells']==pool[1]['cells']==28600, 'Common pool size')
    require(a[0]+a[2]==b[0]+b[2] and a[1]+a[3]==b[1]+b[3], 'Totals differ after relabeling')
    matched = {}
    for r in fixed:
        key = r['unit']
        require(key in units,'Unknown pair in common subset')
        x,y = r['source_delta'],r['marker_delta']
        m,n = r['mac_to_mono_only'],r['mono_to_mac_only']
        first = ((m-x)+(y-n))/2
        second = ((n-x)+(y-m))/2
        require(abs(first+second-(y-x))<1e-10,'Attribution failed')
        matched[key] = dict(source=x,marker=y,change=y-x,flip=x*y<0,
                            mac_to_mono_contribution=first,mono_to_mac_contribution=second,
                            mac_to_mono_reproduces=x*y<0 and x*m<0,
                            mono_to_mac_reproduces=x*y<0 and x*n<0)
    W = list(matched.values())
    overall = dict(cells=pool[0]['cells'],reversed=[k for k,r in matched.items() if r['flip']],
                   retained_mean_change=mean(r['change'] for r in W if not r['flip']))
    for label in totals:
        overall[label] = dict(mean=mean(r[label] for r in W), positive=sum(r[label]>0 for r in W),
                              pooled=contrast(totals[label]))
    for direction in ['mac_to_mono','mono_to_mac']:
        overall[direction] = dict(mean=mean(r[direction+'_contribution'] for r in W),
                                  reproduced=sum(r[direction+'_reproduces'] for r in W))
    return dict(primary=primary,studies=studies,units=units,fixed=overall,matched=matched)

if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('data',nargs='?',type=Path,default=Path(__file__).resolve().parent)
    parser.add_argument('--s2-text',type=Path,help='Plain text of Table S2 instead of the three CSV files')
    parser.add_argument('--out',type=Path)
    args = parser.parse_args()
    report = json.dumps(analyze(args.data,args.s2_text),indent=2,allow_nan=False)
    if args.out:
        with args.out.open('x',encoding='utf8') as f:
            f.write(report+'\n')
    else:
        print(report)
