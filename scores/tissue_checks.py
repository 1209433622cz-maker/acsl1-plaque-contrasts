"""Run on user-supplied source summaries as documented in the README."""
from pathlib import Path
import numpy as np,pandas as pd,sys
from scipy.stats import t,false_discovery_control as bh
d=k=N=Path(sys.argv[1])
U=Path(sys.argv[2]);U.mkdir(exist_ok=False,parents=True)
def save(t,x): x.to_csv(U/(t+'.tsv'),index=False,sep='\t',float_format='%.13g')
def check(a,b,tol=2e-8):
    np.testing.assert_allclose(a,b,atol=tol,rtol=1e-7)
def walk(n,idx,weight):
    w=np.abs(weight);a=np.full(n,-1./(n-len(idx)));a[idx]=w/w.sum();y=a.cumsum()
    return y,y.max() if y.max()>-y.min() else y.min()
def rho(x):
    m=np.column_stack((np.ones(len(x)),x[:,2:]))
    a=x[:,:2]-m@np.linalg.lstsq(m,x[:,:2],rcond=None)[0]
    return (a[:,0]@a[:,1])/np.prod(np.linalg.norm(a,axis=0))
rng=np.random.default_rng(10909)
l=pd.read_table(d/'bike_ranks.tsv');q=pd.read_table(k/'bikeadjust.tsv')
rr=pd.read_table(N/'bike.tsv');assert len(rr)==96
check(rr.corr().iloc[0,1],.0899755832881)
bs=[]
for i,a in q.iterrows():
    if a.control=='none':x=rr[['ACSL1_'+a.material,'I143_'+a.material]].values
    else:
        g=l[(l.control==a.control)&(l.material==a.material)]
        x=g[[w+'_rank' for w in ['ACSL1','I143']+a.control.split('+')]].values
    assert len(x)==a.n
    check(rho(x),a.rho)
    bs.append(np.percentile([rho(x[s]) for s in rng.integers(len(x),size=(10000,len(x)))],[2.5,97.5]))
q[['lo','hi']]=bs;save('bike',q)
y=pd.read_table(k/'iphdonor.tsv');e=pd.read_table(k/'iph.tsv');rows=[]
for j,b in e.iterrows():
    r=y.copy()
    for m in ['IPH_only','FCA_only']:
        if b.group in [m,'IPH_FCA']:r=r[r[m]]
    v=r.ACSL1.values;n=len(v);a=v.mean();d0=v.std(ddof=1)*t.ppf(.975,n-1)/np.sqrt(n)
    x=np.column_stack([np.ones(n),r[['myeloid','smc']]])
    m=np.linalg.pinv(x);w=m@v;h=t.ppf(.975,n-3)*np.linalg.norm(m[0])*np.linalg.norm(v-x@w)/np.sqrt(n-3)
    sums=np.zeros(1)
    for u in v:sums=np.r_[sums+u,sums-u]
    p=np.mean(abs(sums)>=abs(v.sum())-1e-9)
    rows.append([n,(v>0).sum(),a,a-d0,a+d0,p,w[0],w[0]-h,w[0]+h])
q=pd.DataFrame(rows,columns='n up mean lo hi p adjusted adj_lo adj_hi'.split());q['q4']=bh(q.p)
print((q-e[q.columns]).abs().max().max())
check(q,e[q.columns],2e-6)
q.insert(0,'group',e.group);save('iph',q)
