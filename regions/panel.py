"""Matched regional comparisons with a common 306-protein adjustment panel. Reads only the two source workbooks."""
from pathlib import Path
import pandas as pd,numpy as np,openpyxl,sys,hashlib
from scipy.stats import rankdata
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
targets=sorted('ACSL1 CAT OTULINL FUCA1 PLIN2 PDIA4 WARS1 MYO18A TBL2 CPT1A GALM CD300A SLC25A20 SYNPO ALDH18A1 SEPTIN4 COL8A2 CD36 THBS1 PIGR SPP1'.split())
anchors='CD14 AIF1 MSR1 CD163'.split()
adj='HBA1 HBB MYH11 TAGLN'.split()
def matrix(d):
 info=pd.read_excel(next(d.glob('*MOESM4_ESM.xlsx')))
 ref={};panel={}
 for region,n in [('Ncore',110),('Fcap',102),('Media',106)]:
    a=info[info.subregion==region]
    b=a[(a['Protein.Group']==a['Protein.Ids'])&a.Genes.str.fullmatch('[A-Za-z0-9._-]+',na=False)&~a.Genes.duplicated(False)&~a.Genes.isin(targets+anchors+adj)&(a.nobs==n)]
    ref[region]=b.set_index(['Protein.Group','Genes'])['Protein ID']
    if region!='Media':panel[region]=a.set_index('Genes').loc[targets+anchors+adj]
 bg=pd.DataFrame(ref).dropna();assert len(bg)==306
 assert panel['Ncore']['Protein.Group'].tolist()==panel['Fcap']['Protein.Group'].tolist() and len(panel['Ncore'])==29
 wb=openpyxl.load_workbook(next(d.glob('*MOESM2_ESM.xlsx')),read_only=True,data_only=True)
 x={}
 for i,r in enumerate(wb.worksheets[1].values,1):
    if i>=221:break
    if i in [3,116]:
        region='Fcap'if i==116 else 'Ncore'
        ids=panel[region]['Protein ID'].tolist()+bg[region].tolist()
        assert all(r.count(a)==1 for a in ids)
        jj=[r.index(a) for a in ids]
    if str(r[0]).startswith('BB'):
        key,reg,cap=r[0].split('_');assert reg==region
        person=hashlib.sha256(key.encode()).hexdigest()[:14]
        vals=np.array([r[k] for k in jj],float)
        assert len(vals)==335 and np.isfinite(vals).all()
        assert reg not in x.setdefault(person,{})
        x[person][reg]=np.r_[vals[:29],np.median(vals[29:])]
 wb.close()
 out=np.array([[u['Fcap'],u['Ncore']]for k,u in sorted(x.items())if len(u)==2])
 assert out.shape==(100,2,30);return out
def gap(x):
 r=rankdata(x,axis=1).transpose(0,2,1,3)
 z=np.stack([r[:,:,:,25:27].mean(-1),r[:,:,:,27:29].mean(-1),r[:,:,:,29]],axis=-1)
 z-=z.mean(axis=2,keepdims=True)
 y=r[:,:,:,:25];y=y-y.mean(axis=2,keepdims=True)
 a=z.swapaxes(-1,-2);y-=z@np.linalg.solve(a@z,a@y)
 y/=np.linalg.norm(y,axis=2,keepdims=True)
 s=y[:,:,:,:21].swapaxes(2,3)@y[:,:,:,21:]
 return s,s[:,0]-s[:,1]
def run(d,o):
 d=Path(d);o=Path(o);o.mkdir(exist_ok=True,parents=True)
 x=matrix(d);rs,v=gap(x[None]);v=v[0];rs=rs[0]
 boot=np.random.default_rng(70967).integers(0,len(x),(9999,len(x)))
 val=np.concatenate([gap(x[i])[1]for i in np.array_split(boot,100)])
 se=val.std(axis=0,ddof=1);z=np.abs((val-v)/se);maxz=z.max(axis=(1,2))
 critical=np.quantile(maxz,.95,method='higher')
 padj=(1+(maxz[:,None,None]>=abs(v/se)).sum(axis=0))/10000
 rec=[]
 for i,g in enumerate(targets):
    for j,a in enumerate(anchors):
        rec.append([g,a,*rs[:,i,j],v[i,j],*np.quantile(val[:,i,j],[.025,.975]),v[i,j]-critical*se[i,j],v[i,j]+critical*se[i,j],padj[i,j]])
 f=pd.DataFrame(rec,columns='gene anchor cap core gap lo hi simultaneous_lo simultaneous_hi p_max84'.split())
 f.to_csv(o/'panel84.tsv',sep='\t',index=False)
 print(f.query("gene=='ACSL1'").to_string(index=False),flush=True)
 def contrast(y):return gap(y[:,:,:,[0,*range(1,30)]])[1][:,0,0]
 assert targets[0]=='ACSL1'
 rng=np.random.default_rng(7158);idx=np.arange(100);s=[[0,*([v[0,0]]*4)]]
 for k in range(1,21):
    opts=np.stack([np.delete(idx,j)for j in range(len(idx))])
    est=contrast(x[opts]);idx=opts[est.argmin()]
    qu=[np.nan]*3
    if k in (1,5,10,15,20):
        j=rng.random((1999,100)).argsort(axis=1)[:,k:]
        qu=np.quantile(np.concatenate([contrast(x[b]) for b in np.array_split(j,20)]),[.025,.5,.975])
    s.append([k,est.min(),*qu])
 pd.DataFrame(s,columns='removed greedy random_low random_med random_high'.split()).to_csv(o/'panel_stress.tsv',index=False,sep='\t')
 print(s[-1])
if __name__=='__main__':run(*sys.argv[1:])
