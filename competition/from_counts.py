"""Run M19 on independently obtained and aligned count files. No data acquisition."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import load_npz
from competition import prepare,evaluate,summarize
def run(folder,out):
    out.mkdir(exist_ok=False,parents=True)
    manifest=pd.read_table(folder/'manifest.tsv',dtype=str)
    assert manifest.key.nunique()==len(manifest)==33
    records=[]
    for study,key in manifest[['study','key']].values:
        assert Path(key).name==key and key.isalnum()
        root=folder/key
        c=load_npz(root/'counts.npz').tocsr()
        c.sum_duplicates();c.eliminate_zeros()
        assert np.all(c.data>0) and np.all(c.data==np.floor(c.data))
        calls=pd.read_table(root/'calls.tsv',dtype=str,keep_default_na=False)
        assert len(calls)==c.shape[0] and set(calls.group)=={'Mono','Mac'}
        with np.load(root/'index.npz',allow_pickle=False) as m:
            mods=[(m[k],m[k+'_weight']) for k in ('M02','M08','E61','stress_broad')]
            assert [len(ix) for ix,_ in mods]==[20,18,61,1360]
            assert len(m['background'])==18002 and len(set(m['background']))==18002
            for ids in [m['background'],m['I'],m['L'],np.atleast_1d(m['target']),*[q[0] for q in mods]]:
                assert np.issubdtype(ids.dtype,np.integer) and min(ids)>=0 and max(ids)<c.shape[1]
            raw,D,G,C=prepare(c,m['background'],int(m['target'].item()),m['I'],m['L'],m['sign'],mods)
        for group in ('Mono','Mac'):
            keep=calls.group.values==group
            for v in evaluate(raw[keep],D[keep],G[keep],C[keep],calls.fine.values[keep]):
                records.append([study,key,group,int(keep.sum()),*v])
    df=pd.DataFrame(records,columns='study key cell cells model I L IL diff error df'.split())
    st,t=summarize(df)
    for n,d in [('records',df),('studies',st),('summary',t)]:
        d.to_csv(out/(n+'.tsv'),index=False,sep='\t',float_format='%.15g')
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('folder',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    run(args.folder,args.out)
