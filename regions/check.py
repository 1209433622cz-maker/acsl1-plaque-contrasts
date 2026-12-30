from pathlib import Path
import pandas as pd
import numpy as np
from scipy.stats import false_discovery_control
def data(n):return pd.read_table(Path(__file__).with_name(n+'.tsv'))
a=data('region_overlap')
assert a.cases.sum()==112 and a.cases@a.Ncore==110 and a.cases@a.Fcap==102 and a.cases@a.Media==106
n=a.cases@(a.Ncore*a.Fcap)
assert n==100
b=data('coverage')
assert (b.final_n-b.observed_n==b.implied_gap).all()
g=b[b.gene.isin(['ACSL1','CD14'])].groupby('region').implied_gap.sum()
bounds=data('bounds')
for t in bounds.itertuples():
 assert t.max_affected==g[t.region] and t.min_retained==n-g[t.region]
r=data('regional').pivot(index='model',columns='group',values='rho')
np.testing.assert_allclose(r.Fcap-r.Ncore,r.Difference)
p=data('panel84')
assert len(p)==84 and not p.duplicated(['gene','anchor']).any()
np.testing.assert_allclose(p.cap-p.core,p.gap,atol=1e-12)
np.testing.assert_allclose(data('panel_stress').greedy.iloc[0],p.gap.iloc[0])
assert len(data('stress'))==42
print(r.to_string(),p[p.gene=='ACSL1'].to_string(index=False),sep='\n')
for k,y in data('geo_summary').groupby(['method','field']):
 assert len(y)==y.symbol.nunique()==117 and y.n.eq(9).all()
 np.testing.assert_allclose(false_discovery_control(y.p),y.q,atol=1e-10)
 print(k,y[y.symbol=='ACSL1'].to_string(index=False))
print('Passed aggregate checks')
