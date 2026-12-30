"""Additional exploratory diagnostics. Use counts.py and the input format in the README.
No marker fitting, relabeling, exposure prediction, or discovery-threshold tuning."""
import itertools
import numpy as np,pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.stats import rankdata
from competition import basis,design
def match(f):
    dist=np.abs(f[143:,None]-f[None,:143])
    row,ix=linear_sum_assignment(dist)
    assert len(set(ix))==60
    return ix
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
def run(inputs,names,out):
    assert len(inputs)==66
    samples=sorted(inputs,key=lambda t:t[:3])
    f=np.mean([(x[7]>0).mean(axis=0)for x in samples],axis=0)
    selected=match(f)
    pairs=[];metrics=[];measures=[];random=[];splits=[]
    draw=np.random.default_rng(10900)
    sets=np.stack([draw.choice(143,60,replace=False) for _ in range(200)])
    w=np.zeros((203,200));w[sets.T,np.arange(200)]=1/60
    pd.DataFrame(names[sets]).to_csv(out/'random_genes.tsv',sep='\t',index=False)
    for i,(st,key,cell,raw,D,G,C,x,sign)in enumerate(samples):
        assert x.shape==(len(D),203)
        pr=(x>0).mean(0)
        loc=match(pr)
        for method,jj,fr in [('fixed',selected,f),('local',loc,pr)]:
            for j,j1 in enumerate(jj):
                pairs.append([st,key,cell,method,names[143+j],int(sign[j]),names[j1],fr[143+j],fr[j1],pr[143+j],pr[j1]])
        sets6={'I':np.arange(143),'F':selected,'J':loc,'L':np.arange(143,203),'U':np.where(sign>0)[0]+143,'V':np.where(sign<0)[0]+143}
        assert (sign>0).sum()==(sign<0).sum()==30
        weight=np.zeros((203,6))
        for j,(k,ix) in enumerate(sets6.items()):weight[ix,j]=1/len(ix)
        weight[143:,3]*=sign
        Z=basis(np.c_[design(D,G),rankdata(C,axis=0)])
        X=np.log1p(x*(10000./D)[:,None])
        ss=X@weight
        np.testing.assert_allclose(ss[:,[0,3]],raw[:,1:],atol=1e-12)
        np.testing.assert_allclose(.5*(ss[:,4]-ss[:,5]),raw[:,2],atol=1e-12)
        ss[:,0]=raw[:,1];ss[:,3]=raw[:,2]
        # Sum directly for nonnegative arms and the I subsets to make tied values deterministic.
        for j,ind in enumerate([selected,loc]):ss[:,1+j]=X[:,np.sort(ind)].sum(1)/60.
        for j,ind in enumerate(list(sets6.values())[4:]):ss[:,4+j]=X[:,ind].sum(1)/30.
        scores=unit(np.c_[raw[:,0],ss],Z)
        rho=scores[:,0]@scores[:,1:]
        pz=basis(np.c_[design(D,G),C])
        v=residual(np.c_[raw[:,0],ss[:,3:]],pz)
        cv=v[:,0]@v[:,1:]/(len(v)-1)
        np.testing.assert_allclose(cv[0],.5*(cv[1]-cv[2]),rtol=1e-8,atol=1e-14)
        den=abs(cv[1])+abs(cv[2])
        cancel=1-abs(cv[1]-cv[2])/den if den else np.nan
        metrics.append([st,key,cell,len(D),*rho,*cv,cancel,cv[1]*cv[2]>0,rho[4]*rho[5]>0])
        mc=scores[:,0]@unit(X@w,Z)
        random.extend([[st,key,cell,j,u,u-rho[3]]for j,u in enumerate(mc)])
        rng=np.random.default_rng(1091000+i)
        vals=[]
        for rep in range(64):
            aa=rng.binomial(x,0.5)
            # For a fixed full-depth background, the expectation of each half is D/2.
            def norm(t):
                m=np.log1p(t*(20000./D)[:,None])
                rr=np.column_stack([m[:,np.sort(q)].sum(1)/len(q) for q in sets6.values()])
                rr[:,3]=.5*(rr[:,4]-rr[:,5])
                return unit(rr,Z)
            u=norm(aa);v=norm(x-aa)
            cor=(u*v).sum(0);vals.append(cor);splits.append([st,key,cell,rep,*cor])
        vals=np.stack(vals)
        for j,(k,ix) in enumerate(sets6.items()):
            good=np.isfinite(vals[:,j]);n=good.sum()
            v=np.nanquantile(vals[:,j],[.1,.5,.9]) if n>=32 else [np.nan]*3
            measures.append([st,key,cell,k,len(ix),int((pr[ix]>0).sum()),pr[ix].mean(),(x[:,ix].sum(1)>0).mean(),(np.abs(ss[:,j])>1e-12).mean(),rho[j],n,*v])
        if i%10==0:print(i,st,key,cell,flush=True)
    def frame(data,cols,k):
        g=pd.DataFrame(data,columns=cols.split());g.to_csv(out/(k+'.tsv'),sep='\t',index=False,float_format='%.15g',na_rep='NA');return g
    df=frame(metrics,'study key cell cells I F J L U V covL covU covV cancel same_cov same_rank','records')
    frame(pairs,'study key cell method L_gene sign I_gene L_ref I_ref L_rate I_rate','gene_pairs')
    frame(splits,'study key cell replicate I F J L U V','splits')
    cc=frame(measures,'study key cell program n measurable per_gene any nonzero r valid p10 stability p90','quality')
    xx=frame(random,'study key cell draw r delta','random')
    ds=xx.groupby(['draw','cell','study'])[['r','delta']].mean().groupby(level=[0,1]).mean().reset_index()
    ds.to_csv(out/'draws.tsv',sep='\t',index=False)
    z=[];b=[];comp=[]
    for c,d in df.groupby('cell'):
        st=d.groupby('study')[['I','L','U','V','F','J']].mean()
        for lab in ['U','V']:
            z.append([c,lab,*st[lab],st[lab].mean(),studytest(st[lab]),int((d[lab]>0).sum())])
        for meth in ['F','J']:
            y=cc.query('cell==@c').set_index(['program','key'])
            m=y.loc[meth].sort_index();l=y.loc['L'].sort_index()
            assert m.index.equals(l.index)
            det=(m.per_gene-l.per_gene).abs()
            cov=(m['any']-l['any']).abs()
            gap=(m.stability-l.stability).abs()
            pass1=(det<=.02)&(cov<=.10)
            pass2=(m.stability>=.2)&(l.stability>=.2)
            pass3=gap<=.1
            mm=pd.DataFrame(dict(study=m.study,delta=m.r-l.r,det=det,cov=cov,gap=gap,pass1=pass1,pass2=pass2,pass3=pass3))
            for key,row in mm.iterrows():comp.append([c,meth,key,*row.values])
            for label,mask in [('all',pass1|True),('coverage',pass1),('gap_only',pass3),('matched',pass1&pass2&pass3)]:
                s=mm[mask].dropna(subset=['delta'])
                means=s.groupby('study').delta.mean()
                b.append([c,meth,label,len(s),len(means),int((s.delta>0).sum()),means.mean() if len(means)==4 else np.nan,s.delta.mean(),*means.reindex(st.index)])
    order=' '.join(st.index)
    z=pd.DataFrame(z,columns=('cell arm '+order+' mean p positive').split());z['q']=bh(z.p)
    z.to_csv(out/'arms.tsv',sep='\t',index=False)
    frame(b,'cell method rule n studies positive equal4 record_mean '+order,'matched')
    frame(comp,'cell method key study delta det cov gap coverage sufficient close','eligibility')
    print(z.to_string(index=False),flush=True)
