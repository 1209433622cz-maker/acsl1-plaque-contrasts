from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import rankdata
from competition import basis,design,mat
from threadpoolctl import threadpool_limits
import itertools
threadpool_limits(limits=1)
def residual(X,Z):
    R=X-Z@(Z.T@X)
    return R-R.mean(0)
def unit(X,Z):
    V=residual(rankdata(X,axis=0),Z)
    d=np.linalg.norm(V,axis=0)
    return V/np.where(d>1e-10,d,np.nan)
def studytest(v):
    v=np.asarray(v)
    assert len(v)==4 and np.isfinite(v).all()
    return np.mean(np.abs(np.array(list(itertools.product([-1,1],repeat=4)))@v)>=abs(v.sum())-1e-13)
def bh(p):
    p=np.array(p)
    o=np.argsort(p);z=np.empty(len(p))
    z[o]=np.minimum(1,np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1])
    return z
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.cluster import KMeans
from sklearn.metrics import adjusted_rand_score
import sklearn
def match_scores(inputs,names,folder):
    out=Path(folder);out.mkdir(exist_ok=True,parents=True)
    def save(x,k):
     x.to_csv(out/(k+'.tsv'),sep='\t',index=False,float_format='%.14g',na_rep='NA');return x
    def frame(x,k,cols):return save(pd.DataFrame(x,columns=cols.split()),k)
    
    samples=sorted(inputs,key=lambda t:t[:3]);assert len(samples)==66
    f=np.mean([(x[7]>0).mean(axis=0)for x in samples],axis=0)
    up=143+np.where(samples[0][-1]>0)[0]
    assert len(up)==30
    def match(a):return linear_sum_assignment(abs(a[up,None]-a[None,:143]))[1]
    fixed=match(f)
    sets=np.stack([np.sort(t) for t in [np.random.default_rng(11000+j).choice(143,30,replace=False) for j in range(200)]])
    save(pd.DataFrame(names[sets]),'random30_genes')
    pairs=[]; rr=[];ss=[];ra=[]
    for i,(st,key,cell,raw,D,G,C,x,sign)in enumerate(samples):
     assert np.array_equal(143+np.where(sign>0)[0],up)
     p=(x>0).mean(0);loc=match(p)
     for m,ix in [('fixed',fixed),('local',loc)]:
        for a,b in zip(up,ix):pairs.append([st,key,cell,m,names[a],names[b],p[a],p[b],f[a],f[b]])
     Z=basis(np.c_[design(D,G),rankdata(C,axis=0)])
     inds=[up,np.sort(fixed),np.sort(loc)]
     def norm(x,d):
        X=np.log1p(x*(d/D)[:,None])
        return np.column_stack([X[:,ix].sum(1)/30. for ix in inds])
     v=unit(np.c_[raw[:,0],norm(x,10000.)],Z)
     rho=v[:,0]@v[:,1:]
     rng=np.random.default_rng(1091000+i);a=[]
     for rep in range(64):
        left=rng.binomial(x,.5)
        r=(unit(norm(left,20000.),Z)*unit(norm(x-left,20000.),Z)).sum(0)
        a.append(r);ss.append([st,key,cell,rep,*r])
     a=np.array(a)
     for j,(m,ix) in enumerate(zip(['U','fixed','local'],inds)):
        n=np.isfinite(a[:,j]).sum()
        rr.append([st,key,cell,m,len(D),p[ix].mean(),(x[:,ix].sum(1)>0).mean(),rho[j],n,np.nanmedian(a[:,j]) if n>=32 else np.nan])
     X=np.log1p(x[:,:143]*(10000./D)[:,None])
     vv=unit(np.column_stack([X[:,j].sum(1)/30. for j in sets]),Z)
     ra.extend([[st,key,cell,j,r,r-rho[0]] for j,r in enumerate(v[:,0]@vv)])
     if not i%10:print(i,flush=True)
    frame(pairs,'pairs30','study key cell method U_gene I_gene U_rate I_rate U_ref I_ref')
    frame(ss,'split30','study key cell rep U fixed local')
    random=frame(ra,'random30','study key cell draw r diff')
    draws=random.groupby(['cell','draw','study']).mean(numeric_only=True).groupby(level=[0,1]).mean().reset_index()
    save(draws,'draws30');print(draws.groupby('cell')['diff'].describe())
    q=frame(rr,'quality30','study key cell program cells per_gene any r valid stability')
    idx=['study','key','cell']
    u=q.query('program=="U"').set_index(idx)
    cols='per_gene any r valid stability'.split()
    t=q.query('program!="U"').join(u[cols],on=idx,rsuffix='_U')
    t['diff']=t.r-t.r_U
    t['coverage']=(abs(t.per_gene-t.per_gene_U)<=.02)&(abs(t['any']-t.any_U)<=.1)
    t['strict']=t.coverage&(t.stability>=.20)&(t.stability_U>=.20)&(abs(t.stability-t.stability_U)<=.10)&(t.valid>=32)&(t.valid_U>=32)
    save(t,'comparison30')
    su=[]
    for (m,c),g in t.groupby(['program','cell']):
     for k in ['all','coverage','strict']:
        h=g if k=='all' else g[g[k]]
        z=h.groupby('study')[['r','r_U','diff']].mean()
        su.append([m,c,k,len(h),len(z),(h['diff']>0).sum(),*z.mean(),h.stability.median(),h.stability_U.median(),studytest(z['diff']) if k=='all' and m=='fixed' else np.nan])
    res=pd.DataFrame(su,columns='method cell gate n studies positive I U gap stabilityI stabilityU P'.split());a=res.P.notna();res.loc[a,'q']=bh(res.loc[a,'P'].values);print(save(res,'summary30').to_string(index=False))
def project(samples,names,X,genes,folder):
    X=list(X)
    out=Path(folder);out.mkdir(exist_ok=True,parents=True)
    def save(x,k):
     x.to_csv(out/(k+'.tsv'),sep='\t',index=False,float_format='%.14g',na_rep='NA');return x
    def frame(x,k,cols):return save(pd.DataFrame(x,columns=cols.split()),k)
    
    assert len(samples)==len(X)==66 and not set(genes)&set(names)
    save(pd.DataFrame(dict(gene=genes)),'background')
    vv=[];proj=[];studies=np.array([t[0] for t in samples]);cells=np.array([t[2] for t in samples])
    for i,y in enumerate(X):
        D=y.sum(axis=1).A1;G=y.getnnz(axis=1);assert min(D)>0
        y=y.astype(float);y.data=np.log1p(y.data*np.repeat(1e4/D,np.diff(y.indptr)))
        q=basis(design(D,G));proj.append(q);X[i]=y
        vv.append((y.power(2).sum(0).A1-((y.T@q)**2).sum(1))/len(D))
    vv=np.array(vv)
    def fit(pool,rng):
        dat=np.vstack([z[rng.choice(len(z),120,replace=len(z)<120)] for z in pool])
        s=StandardScaler().fit(dat);d=s.transform(dat)
        p=PCA(n_components=10,svd_solver='randomized',random_state=110).fit(d)
        k=KMeans(n_clusters=3,random_state=110,n_init=10).fit(p.transform(d))
        return lambda z:k.predict(p.transform(s.transform(z))),p.explained_variance_ratio_.sum()
    def corr(raw,D,G,C,extra):
        m=np.c_[design(D,G),rankdata(C,axis=0),extra]
        r,e,df=mat(rankdata(raw,axis=0),m)
        return [r[0,1],r[0,2],r[0,1]-r[0,2],df,e]
    rows=[]; strata=[];info=[];sel=[]
    for c in np.unique(cells):
     for h in np.unique(studies):
        train=np.where((cells==c)&(studies!=h))[0];test=np.where((cells==c)&(studies==h))[0]
        score=np.mean([vv[(cells==c)&(studies==s)].mean(0) for s in np.unique(studies)if s!=h],axis=0)
        cols=np.argsort(-score,kind='stable')[:300];assert min(score[cols])>0
        sel.extend([[h,c,j+1,genes[u],score[u]] for j,u in enumerate(cols)])
        def extract(i):
            z=X[i][:,cols].toarray();q=proj[i]
            return z-q@(q.T@z)
        pool=[extract(i)for i in train]
        rng=np.random.default_rng(11001+len(info))
        classifier,exp=fit(pool,rng)
        subs=[r[rng.choice(len(r),len(r)//2,replace=False)] for r in pool]
        half,_=fit(subs,rng)
        joint=[];other=[]
        for i in test:
            st,key,cell,raw,D,G,C,x,sign=samples[i]
            z=extract(i);lab=classifier(z);alt=half(z)
            joint.extend(lab);other.extend(alt)
            extra=pd.get_dummies(lab,drop_first=True,dtype=float).values
            rows.append([h,key,c,len(z),len(np.unique(lab)),adjusted_rand_score(lab,alt),*corr(raw,D,G,C,extra)])
            for j in range(3):
                a=lab==j;n=a.sum();nt=(raw[a,0]>0).sum()
                ok=n>=30 and nt>=10
                b=corr(raw[a],D[a],G[a],C[a],np.zeros((n,0)))if ok else [np.nan]*5
                strata.append([h,key,c,j,n,nt,ok,*b])
        info.append([h,c,len(train),len(test),len(joint),exp,adjusted_rand_score(joint,other),*np.bincount(joint,minlength=3)])
        print(info[-1],flush=True)
    frame(sel,'state_features','study cell rank gene variance')
    frame(info,'state_transfer','study cell training held cells PC10 ARI n0 n1 n2')
    d=frame(rows,'state_adjusted','study key cell n k ARI I L gap df error')
    g=frame(strata,'state_within','study key cell label n detected eligible I L gap df error')
    assert len(d)==66 and len(g)==198 and g.n.sum()==36633
    cols=['I','L','gap']
    w=g[g.eligible].groupby(['study','key','cell'])[cols].mean().reset_index()
    w['k']=g[g.eligible].groupby(['study','key','cell']).size().values
    save(w,'state_record')
    xx=[]
    for label,x in [('adjusted',d),('within',w),('two',w[w.k>=2])]:
     for c,t in x.groupby('cell'):
        s=t.groupby('study')[cols].mean()
        for st,u in t.groupby('study'):xx.append([label,c,st,len(u),len(s),sum(u.I>0),sum(u.gap>0),*u[cols].mean()])
        xx.append([label,c,'equal',len(t),len(s),sum(t.I>0),sum(t.gap>0),*s.mean()])
    a=frame(xx,'state_summary','model cell study records studies posI posgap I L gap')
    print(a[a.study=='equal'].to_string(index=False));print('sklearn',sklearn.__version__)
