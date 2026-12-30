import numpy as np,pandas as pd
from scores import studytest,bh
def count_components(n_mono,n_mac,umi_mono,umi_mac,gene_mono,gene_mac):
    if min(n_mono,n_mac,umi_mono,umi_mac,gene_mono,gene_mac)<=0:raise ValueError('Inspect zero counts separately')
    terms=np.log2([n_mono/n_mac,(umi_mono/n_mono)/(umi_mac/n_mac),(gene_mono/umi_mono)/(gene_mac/umi_mac)])
    assert np.isclose(terms.sum(),np.log2(gene_mono/gene_mac))
    return terms
def macrophage_terms(mono_cpm,umi,target):
    u=np.asarray(umi,dtype=float);x=np.asarray(target,dtype=float)
    assert len(u)==len(x) and min(u)>0
    v=u/u.sum()*(mono_cpm-1e6*x/u)
    assert np.isclose(v.sum(),mono_cpm-1e6*x.sum()/u.sum())
    omit=np.log2((1+mono_cpm)/(1+1e6*(x.sum()-x)/np.where(u.sum()>u,u.sum()-u,np.nan)))
    return v,omit
def contributions(g):
    a=g.pivot(index=['study','key','gene'],columns='lineage',values='contribution')
    assert a.shape==(33*143,2) and not a.isna().any().any()
    m=(a.mono-a.macro).groupby(['gene','study']).mean().unstack()
    assert m.shape==(143,4)
    m['P']=m.apply(studytest,axis=1);m['q']=bh(m.P.values)
    return m
