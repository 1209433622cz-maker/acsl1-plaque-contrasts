"""Paired plaque regional reanalysis. Does not export participant identifiers or intensities."""
from pathlib import Path
import sys,itertools,hashlib
import numpy as np,pandas as pd,openpyxl
from scipy.stats import rankdata,kendalltau
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
def save(x,p):x.to_csv(p,sep='\t',index=False,na_rep='NA',float_format='%.14g')
def digest(k):return hashlib.sha256(k.encode()).hexdigest()[:14]
def read(d,o):
 f=next(d.glob('*MOESM2_ESM.xlsx'));g=next(d.glob('*MOESM4_ESM.xlsx'))
 info=pd.read_excel(g)
 sizes=dict(Ncore=110,Fcap=102,Media=106)
 genes='ACSL1 CD14 HBA1 HBB MYH11 TAGLN'.split()
 excl=genes+['CD163','MSR1','AIF1']
 ids='P33121 P08571 P69905 P68871 P35749 Q01995'.split()
 refs={};reg={};cov=[]
 for area,n in sizes.items():
    a=info[info.subregion==area]
    q=a.set_index('Genes').loc[genes];assert q['Protein.Group'].tolist()==ids
    reg[area]=q['Protein ID'].tolist()
    use=a[(a['Protein.Group']==a['Protein.Ids'])&a.Genes.str.fullmatch('[A-Za-z0-9._-]+',na=False)&~a.Genes.duplicated(False)&~a.Genes.isin(excl)&(a.nobs==n)]
    refs[area]=use.set_index(['Protein.Group','Genes'])['Protein ID']
    for k,b in q.iterrows():cov.append([area,k,b['Protein.Group'],n,int(b.nobs),n-int(b.nobs)])
 ref=pd.DataFrame(refs).dropna().sort_index();assert len(ref)==308
 wb=openpyxl.load_workbook(f,read_only=True,data_only=True)
 print('Sheets',[(x.title,x.max_row,x.max_column) for x in wb],flush=True)
 rows=[];info0=[]
 for i,r in enumerate(wb.worksheets[1].values,1):
    if i in (3,116,221):
        area={3:'Ncore',116:'Fcap',221:'Media'}[i]
        a=pd.Index(r)
        cols=reg[area]+ref[area].tolist()
        assert all(r.count(c)==1 for c in cols)
        sel=[r.index(c)for c in cols]
    if str(r[0]).startswith('BB'):
        code,k,cap=r[0].split('_');assert k==area
        y=np.array([r[j]for j in sel],float);assert np.isfinite(y).all()
        rows.append([digest(code),k,cap,*y[:6],np.median(y[6:])])
 wb.close()
 df=pd.DataFrame(rows,columns=['case','region','cap',*genes,'background'])
 assert len(df)==318 and df.case.nunique()==112 and not df.duplicated(['case','region']).any() and df.groupby('case').cap.nunique().max()==1
 pres=pd.crosstab(df.case,df.region)
 assert pres.sum().to_dict()==sizes
 ct=pres.groupby(['Ncore','Fcap','Media']).size().reset_index(name='cases')
 save(ct,o/'region_overlap.tsv');print(ct,flush=True)
 df2=pd.DataFrame(cov,columns='region gene accession final_n observed_n implied_gap'.split())
 save(df2,o/'coverage.tsv');print(df2[df2.gene.isin(genes[:2])],flush=True)
 sets=[df[df.region==q].set_index('case')for q in sizes]
 pair=sets[0].index.intersection(sets[1].index).sort_values();assert len(pair)==100
 arr=np.stack([v.loc[pair,genes+['background']].values for v in sets[:2]],axis=1)
 return arr,df2
def fit(x):
 r=rankdata(x,axis=0);ans=[]
 for i in range(2):
    z=r[:,i,:];m=np.c_[np.ones(len(z)),z[:,2:4].mean(1),z[:,4:6].mean(1),z[:,6]]
    s=[]
    for j in [1,3,4]:
        u=m[:,:j];v=z[:,:2]-u@np.linalg.lstsq(u,z[:,:2],rcond=None)[0]
        s.append((v[:,0]@v[:,1])/np.prod(np.linalg.norm(v,axis=0)))
    ans.append(s)
 return np.array([ans[0],ans[1],np.subtract(ans[1],ans[0])])
def run(d,o):
 d=Path(d);o=Path(o);o.mkdir(exist_ok=True,parents=True)
 X,c=read(d,o)
 q=fit(X);print(q,flush=True)
 loo=np.stack([fit(np.delete(X,i,axis=0))for i in range(len(X))])
 boot=np.stack([fit(X[ix]) for ix in np.random.default_rng(70967).integers(0,len(X),(9999,len(X)))])
 r=[]
 for i,k in enumerate(['Ncore','Fcap','Difference']):
    for j,m in enumerate(['Raw','RBC + SMC','RBC + SMC + background']):
        r.append([k,m,100,q[i,j],*np.quantile(boot[:,i,j],[.025,.975]),loo[:,i,j].min(),loo[:,i,j].max()])
 save(pd.DataFrame(r,columns='group model n rho lo hi min_omit max_omit'.split()),o/'regional.tsv')
 bounds=[];num=0;pos=[]
 for i,k in enumerate(['Ncore','Fcap']):
    t=c[(c.region==k)&c.gene.isin(['ACSL1','CD14'])]
    n=len(X);dropped=int(t.implied_gap.sum());num+=dropped
    x,y=X[:,i,:2].T
    ii,jj=np.triu_indices(n,1)
    score=np.sign((x[ii]-x[jj])*(y[ii]-y[jj])).sum()
    denom=n*(n-1)/2;remain=n-dropped;m=remain*(remain-1)/2
    bounds.append([k,n,dropped,remain,score/denom,(score-denom+m)/m])
    ranks=rankdata(X[:,i,:2],axis=0)
    for a,b in zip(*ranks.T):pos.append([k,a,b])
 save(pd.DataFrame(pos,columns='region ACSL1 CD14'.split()),o/'ranks_local.tsv')
 save(pd.DataFrame(bounds,columns='region n max_affected min_retained tau_a lower_bound'.split()),o/'bounds.tsv')
 print(bounds,flush=True)
 x=[]
 for j in [0,2]:
    use=np.arange(len(X))
    for k in range(num+1):
        cur=fit(X[use])[2];x.append([j,k,len(use),*cur])
        if k<num:
            values=np.stack([fit(X[np.delete(use,h)])[2]for h in range(len(use))]);use=np.delete(use,values[:,j].argmin())
 save(pd.DataFrame(x,columns='objective removed retained raw markers background'.split()),o/'stress.tsv')
 print(x[-1])
if __name__=='__main__':run(*sys.argv[1:])
