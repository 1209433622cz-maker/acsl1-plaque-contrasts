from contrasts import *
from pathlib import Path
def read(k):return pd.read_table(Path(__file__).with_name(k+'.tsv'))
a=read('components')
np.testing.assert_allclose(a.number+a.recovery+a.fraction,a.total,atol=1e-10)
assert len(a)==10 and a.iloc[0:4].n.sum()==33 and a.iloc[0:4].mono_higher.sum()==31
m=read('matching').query("method=='fixed' and gate=='all'").set_index('cell')
j=read('studymeans')
p=[]
for cell in m.index:
    x=j[j.cell==cell]
    np.testing.assert_allclose(x.r-x.r_U,x['diff'],atol=1e-10)
    np.testing.assert_allclose(x['diff'].mean(),m.loc[cell,'gap'],atol=1e-10)
    p.append(studytest(x['diff']))
np.testing.assert_allclose(p,m.P);np.testing.assert_allclose(bh(np.array(p)),m.q)
s=read('strata')
for (model,cell),v in s.groupby(['model','cell']):
    u=v[v.study!='equal'];a=v[v.study=='equal'].iloc[0]
    assert len(u)==4 and u.records.sum()==a.records and u.posI.sum()==a.posI
    for k in ['I','L','gap']:assert abs(u[k].mean()-a[k])<1e-10
assert read('projection').cells.sum()==36633
assert len(read('draws'))==400 and len(read('leaders'))==8
print('Aggregate checks passed. No cell data are included.')
