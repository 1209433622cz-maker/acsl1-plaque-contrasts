"""Offline check of aggregate estimates. See README.md for data scope."""
from pathlib import Path
import pandas as pd
import numpy as np
from scipy import stats
from competition import exact
base=Path(__file__).resolve().parent
studies=pd.read_table(base/'studies.tsv')
overall=pd.read_table(base/'summary.tsv')
assert len(studies)==48 and len(overall)==12
tests=0
def eq(a,b):
    global tests
    assert np.allclose(a,b,atol=2e-11,rtol=0),(a,b)
    tests+=np.size(a)
for rec in overall.itertuples():
    sub=studies[(studies.model==rec.model)&(studies.cell==rec.cell)]
    assert sorted(sub.n)==[3,6,7,17] and sub.study.nunique()==4
    x=(sub.I-sub.L).to_numpy()
    eq(x,sub['diff'])
    eq((sub.lo+sub.hi)/2,x)
    eq([sub.n.sum(),sub.positive.sum(),(x>0).sum()],[rec.n,rec.positive,rec.studies_positive])
    eq([sub.I.mean(),sub.L.mean(),x.mean()],[rec.I,rec.L,rec.diff])
    omit=[np.delete(x,j).mean() for j in range(4)]
    eq([min(omit),max(omit)],[rec.min_omit,rec.max_omit])
    if rec.model=='common':eq(exact(x),rec.p)
for frame in (studies,overall):
    common=frame[frame.model=='common']
    eq(stats.false_discovery_control(common.p.values),common.q.values)
    assert frame[frame.model!='common'].p.isna().all()
print('PASS',tests,'aggregate checks')
print(overall[overall.model=='common'][['cell','positive','n','I','L','diff','p','q']].to_string(index=False))
