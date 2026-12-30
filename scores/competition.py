"""Matched transcriptional program comparisons. No network calls. See Methods and table notes."""
import numpy as np
from scipy import stats
import pandas as pd

def prepare(counts,background,target,I,L,sign,adjust):
    """Indices in the columns of a cells-by-genes CSR count matrix. No names or barcodes required."""
    assert len(I)==143 and len(L)==60 and len(set(I)|set(L)|{target})==204
    assert not set(background)&set([target,*I,*L])
    sign=np.asarray(sign); assert (sign==1).sum()==(sign==-1).sum()==30
    x=counts[:,background];D=x.sum(axis=1).A1.astype(float);G=x.getnnz(axis=1)
    assert min(D)>0
    def norm(keys):
        z=counts[:,keys].astype(float);z.data=np.log1p(z.data*np.repeat(10000./D,np.diff(z.indptr)))
        return z
    Y=norm([target]).toarray().ravel()
    i=norm(I).sum(axis=1).A1/143.
    l=norm(L)@sign/60.
    C=[]
    for k,w in adjust:
        assert set(k).isdisjoint([target,*I,*L])
        if len(k):C.append(norm(k)@w/len(w))
    return np.c_[Y,i,l],D,G,np.column_stack(C)

def design(D,G):
    a,b=np.log1p(D),np.log1p(G);a-=a.mean();b-=b.mean()
    return np.column_stack([np.ones(len(D)),a,b,a*a,b*b,a*b])
def basis(Z):
    u,s,_=np.linalg.svd(Z,full_matrices=False)
    return u[:,s>1e-10*s[0]]
def mat(U,Z):
    Q=basis(Z);R=U-Q@(Q.T@U);sd=np.linalg.norm(R,axis=0)
    assert min(sd)>1e-10 and len(U)-Q.shape[1]>=5
    r=np.corrcoef(R.T)
    # Second least-squares residual reconstruction
    alt=U-Z@np.linalg.lstsq(Z,U,rcond=1e-10)[0]
    err=np.abs(np.corrcoef(alt.T)-r).max()
    assert err<1e-8,err
    return r,err,len(U)-Q.shape[1]
def evaluate(raw,D,G,C,states):
    assert len(D)>=30 and (raw[:,0]>0).sum()>=10
    tech=design(D,G);rank=stats.rankdata(raw,axis=0,method='average')
    ranked=np.c_[tech,stats.rankdata(C,axis=0,method='average')]
    records=[]
    for label,v,m in [('common',rank,ranked),('pearson',raw,np.c_[tech,C]),('state',rank,np.c_[ranked,pd.get_dummies(pd.Series(states),drop_first=True,dtype=float).values]),('technical',rank,tech)]:
        r,err,df=mat(v,m);a,b,c=r[0,1],r[0,2],r[1,2]
        records.append([label,a,b,c,a-b,err,df])
        if label=='common':
            records.append(['absolute',abs(a),abs(b),c,abs(a)-abs(b),err,df])
            aa=(a-b*c)/np.sqrt((1-b*b)*(1-c*c));bb=(b-a*c)/np.sqrt((1-a*a)*(1-c*c))
            ia,e1,d1=mat(v[:,[0,1]],np.c_[ranked,v[:,2]])
            ib,e2,d2=mat(v[:,[0,2]],np.c_[ranked,v[:,1]])
            e=max(e1,e2,abs(ia[0,1]-aa),abs(ib[0,1]-bb))
            assert e<1e-8 and min(d1,d2)>=5
            records.append(['mutual',aa,bb,c,aa-bb,e,min(d1,d2)])
    return records
def exact(x):
    x=np.asarray(x);assert np.all(np.isfinite(x)) and len(x)<=19
    perm=np.array([0.])
    for y in x:perm=np.r_[perm+y,perm-y]
    return np.mean(np.abs(perm)>=abs(x.sum())-1e-12)
def summarize(df):
    st=[];overall=[]
    for (model,cell),g in df.groupby(['model','cell'],sort=False):
        z=g.groupby('study',sort=False)[['I','L','diff']].mean()
        assert len(z)==4 and len(g)==33
        for s,h in g.groupby('study',sort=False):
            x=h['diff'];n=len(x);delta=stats.t.ppf(.975,n-1)*stats.sem(x)
            st.append([model,cell,s,n,(x>0).sum(),*z.loc[s],x.mean()-delta,x.mean()+delta,exact(x) if model=='common' else np.nan])
        x=z['diff'];omits=(x.sum()-x)/3
        overall.append([model,cell,len(g),(g['diff']>0).sum(),(g.I>0).sum(),(g.L>0).sum(),(x>0).sum(),*z.mean(),omits.min(),omits.max(),exact(x) if model=='common' else np.nan])
    def table(x,cols):
        a=pd.DataFrame(x,columns=cols.split())
        ok=a.model=='common';a.loc[ok,'q']=stats.false_discovery_control(a.loc[ok,'p'].to_numpy())
        return a
    return table(st,'model cell study n positive I L diff lo hi p'),table(overall,'model cell n positive positive_I positive_L studies_positive I L diff min_omit max_omit p')
