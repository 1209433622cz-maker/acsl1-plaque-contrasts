"""Matched plaque myeloid states. Input is a directory of GEO triplets and definition tables. Output contains no barcodes."""
from pathlib import Path
import sys,hashlib,itertools
import numpy as np,pandas as pd
import scipy.io as sio
from scipy.optimize import linear_sum_assignment
from scipy.stats import hypergeom,false_discovery_control,binomtest
from threadpoolctl import threadpool_limits
threadpool_limits(limits=1)
sio._fast_matrix_market.PARALLELISM=1
markers='CD68 CSF1R LST1 FCER1G MARCO LPL GPNMB FABP4 FABP5'.split()
def tab(p):return pd.read_table(p,keep_default_na=False)
def save(x,p):x.to_csv(p,sep='\t',index=False,na_rep='NA',float_format='%.14g')
def match(h,c,d,g):
 rev=len(h)>len(c)
 l,r=(c,h)if rev else(h,c)
 dist=np.zeros((len(l),len(r)));ok=np.ones_like(dist,dtype=bool)
 for u in [d,g]:
    a=u[l,None]+1;b=u[None,r]+1
    ok&=20*np.maximum(a,b)<=21*np.minimum(a,b)
    dist+=np.abs(np.log(a)-np.log(b))
 base=len(l)*2*np.log(1.05)+1
 a,b=linear_sum_assignment(np.c_[np.where(ok,dist,2*base),np.full((len(l),len(l)),base)])
 j=b<len(r);a,b=a[j],b[j];assert ok[a,b].all()
 return (r[b],l[a])if rev else(l[a],r[b])
def result(d):
 v=d.fillna(0).to_numpy()
 assert v.shape==(9,117)
 s=np.array(list(itertools.product([-1,1],repeat=len(v))))
 p=(np.abs(s@v)>=abs(v.sum(0))-1e-8).mean(0)
 w=np.random.default_rng(353275).multinomial(len(v),np.full(len(v),1/len(v)),20000)
 lo,hi=np.quantile((w/len(v))@v,[.025,.975],axis=0)
 o=(v.sum(0)-v)/(len(v)-1)
 t=pd.DataFrame(dict(symbol=d.columns,n=d.notna().sum().values,estimate=v.mean(0),lo=lo,hi=hi,positive=(v>0).sum(0),p=p,q=false_discovery_control(p),min_omit=o.min(0),max_omit=o.max(0)))
 t.loc[t.n==0,t.columns[2:]]=np.nan
 return t
def run(D,O):
 D=Path(D);O=Path(O);O.mkdir(exist_ok=True,parents=True)
 a=set(tab(D/'panel102.tsv').Ensembl);b=a|set(tab(D/'panel76.tsv').ensembl_gene_id)
 k=tab(D/'candidates.tsv');ids=k.ensembl_id.to_numpy()
 mg=tab(D/'mapping.tsv').set_index('symbol').loc[markers,'ensembl_gene_id'].to_numpy()
 assert len(a)==102 and len(b)==172 and len(set(ids))==117 and not set(mg)&(b|set(ids))
 c=b|set(mg);m=c|set(ids);assert len(c)==181
 rec=[];cap=[];ver=[];src=[]
 check=(D/'labels.tsv').exists()
 if check:
    labels=tab(D/'labels.tsv')
    archive=tab(D/'pairs.tsv').query("stratum=='all'")
 for i in range(12):
    gsm='GSM'+str(10172607+i)
    f,g,t=[next((D/'GEO').glob(gsm+'*'+s))for s in ['features.tsv.gz','barcodes.tsv.gz','matrix.mtx.gz']]
    for path in [f,g,t]:
        with path.open('rb')as fh:src.append([path.name,path.stat().st_size,hashlib.file_digest(fh,'sha256').hexdigest()])
    ft=pd.read_table(f,header=None,keep_default_na=False);bc=pd.read_table(g,header=None)[0].values
    fe=pd.Index(ft[0]);assert fe.is_unique and len(set(bc))==len(bc)
    M=sio.mmread(str(t)).T.tocsr()
    assert M.shape==(len(bc),len(fe)) and M.data.min()>0 and (M.data==np.floor(M.data)).all()
    def total(mask):return M[:,mask].sum(axis=1).A1.astype('int64')
    def background(s):
        v=M[:,~fe.isin(s)];return v.sum(1).A1.astype('int64'),np.diff(v.indptr).astype('int64')
    dep=M.sum(1).A1.astype('int64')
    db,gb=background(b);d0=total(~fe.isin(a));dc,gc=background(c);dm,gm=background(m)
    mt=total((~fe.isin(b))&ft[1].str.startswith('MT-').values)
    qc=(db>=500)&(db<=50000)&(gb>=200)&(gb<=8000)&(mt<=.2*db)
    mi=fe.get_indexer(mg);assert mi.min()>=0
    hit=M[:,mi].toarray()>0
    l=hit[:,:4].sum(1);v=hit[:,4].astype(int)+hit[:,5:7].any(1)+hit[:,7:].any(1)
    eligible=qc&(l>=3);h=np.where(eligible&(v==3))[0];control=np.where(eligible&(v<=1))[0]
    if check:
        old=labels[labels.gsm==gsm];ix=np.where(eligible)[0]
        np.testing.assert_array_equal(bc[ix],old.barcode)
        for arr,col in [(l,'lineage_votes'),(v,'lipid_votes'),(db,'depth_without_union'),(d0,'depth_without_102'),(dc,'depth_without_endpoints_markers'),(gc,'detected_background')]:
            np.testing.assert_array_equal(arr[ix],old[col])
    gene=fe.get_indexer(ids);good=gene>=0
    counts=np.zeros((len(bc),117),int);counts[:,good]=M[:,gene[good]].toarray()
    for method,depth,width in [('original',d0,gc),('excluded',dm,gm)]:
        r,z=match(h,control,depth,width)
        include=min(len(h),len(control))>=30 and len(r)>=15
        if method=='original':first=include
        else:include=include and first
        cap.append([gsm,method,len(bc),int(qc.sum()),int(eligible.sum()),len(h),len(control),len(r),include])
        print(gsm,method,len(h),len(control),len(r),include,flush=True)
        if not include:continue
        if check and method=='original':
            o=archive[archive.gsm==gsm];a0=set(zip(o.high_barcode,o.comparison_barcode));new=set(zip(bc[r],bc[z]))
            u=pd.Index(bc).get_indexer(o.high_barcode);w=pd.Index(bc).get_indexer(o.comparison_barcode)
            assert min(u.min(),w.min())>=0 and len(np.unique(np.r_[u,w]))==len(o)*2
            np.testing.assert_array_equal(dep[u],o.high_umi);np.testing.assert_array_equal(dep[w],o.comparison_umi)
            np.testing.assert_array_equal(np.minimum(dep[u],dep[w]),o.retained_umi)
            ver.append([gsm,len(o),len(new),len(a0&new),len(set(u)&set(r)),len(set(w)&set(z))])
            if a0!=new:print('Alternate optimum or difference',ver[-1],flush=True)
        retained=np.minimum(dep[r],dep[z])
        def metrics(j):
            x=counts[j];row,col=np.where(x>0)
            prob=np.zeros_like(x,float);prob[row,col]=hypergeom.sf(0,dep[j[row]],x[row,col],retained[row])
            return prob.mean(0)*100,(x>0).sum(0),x.sum(0)/dep[j].sum()*1e6
        hi,hu,hc=metrics(r);lo,lu,lc=metrics(z)
        for j,sym in enumerate(k.symbol):
            rec.append([gsm,method,sym,len(r),int(good[j]),*([hi[j],lo[j],hi[j]-lo[j],hu[j],lu[j],hc[j],lc[j],np.log2((hc[j]+.5)/(lc[j]+.5))] if good[j]else [np.nan]*8)])
    del M
 def df(rows,cols,n):
    u=pd.DataFrame(rows,columns=cols.split());save(u,O/(n+'.tsv'));return u
 df(src,'source bytes sha256','geo_files');df(cap,'gsm method cells qc myeloid high control paired include','geo_eligibility')
 if check:df(ver,'gsm archived generated common_pairs common_high common_control','geo_pairs')
 t=df(rec,'gsm method symbol pairs measured high_pp comparison_pp delta_pp detected_high detected_comparison high_cpm comparison_cpm log2_cpm_delta','geo_units')
 summary=pd.concat([result(v.pivot(index='gsm',columns='symbol',values=field)).assign(method=u,field=field)for u,v in t.groupby('method')for field in ['delta_pp','log2_cpm_delta']])
 save(summary,O/'geo_summary.tsv');print(summary.query("symbol=='ACSL1'").to_string(index=False))
if __name__=='__main__':run(*sys.argv[1:])
