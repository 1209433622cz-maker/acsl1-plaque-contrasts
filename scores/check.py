from pathlib import Path
from itertools import product
import numpy as np,pandas as pd
from scipy.stats import false_discovery_control as adjust
root=Path(__file__).resolve().parent
def inp(k):return pd.read_table(root/(k+'.tsv'))
def ck(v,b):np.testing.assert_allclose(v,b,atol=1e-11,rtol=1e-8)
a=inp('arms')
x=a[['Bashore','GSE159677','GSE210152','GSE246315']].values
ck(x.mean(1),a['mean'])
flip=np.array(list(product([-1,1],repeat=4)))
p=(np.abs(x@flip.T)>=np.abs(x.sum(1))[:,None]-1e-12).mean(1)
ck(p,a.p);ck(adjust(p),a.q)
print('Components: means and four two-sided sign tests',p)
g=inp('hallmark');assert len(g)==300
for k,q in g.groupby(['cohort','mode']):
    assert len(q)==q.ID.nunique()==50
    ck(adjust(q.pvalue),q.BH);ck(adjust(q.P_CAMERA),q.BH_CAMERA)
q=g.dropna(subset=['es_reconstructed']);ck(q.ES,q.es_reconstructed);assert len(q)==104
print('Enrichment: both BH families in 6 analyses, 104 point estimates')
q=inp('iph');ck(adjust(q.p),q.q4);ck(q['mean'],(q.lo+q.hi)/2);ck(q.adjusted,(q.adj_lo+q.adj_hi)/2)
print('Hemorrhage: four-test correction and interval centers')
for k,v in inp('draws').groupby('cell'):
    assert len(v)==200
    print(k,'number positive draws',int((v.delta>0).sum()),'percentiles',np.quantile(v.delta,[.025,.5,.975]))
print(inp('matching').query("rule=='matched'").to_string(index=False))
print(inp('stability').query("program in ['F','L']").to_string(index=False))
print(inp('bike').query("control=='age+myeloid'").to_string(index=False))
