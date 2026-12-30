"""Run M21 and M22 on independently obtained and aligned count files. No data acquisition."""
import argparse
from pathlib import Path
import numpy as np,pandas as pd
from scipy.sparse import load_npz
from competition import prepare
import components
def run(folder,out):
    out.mkdir(exist_ok=False,parents=True)
    manifest=pd.read_table(folder/'manifest.tsv',dtype=str)
    assert manifest.key.nunique()==len(manifest)==33
    records=[]
    names=np.array(["I%03d"%(i+1) for i in range(143)]+["L%02d"%(i+1) for i in range(60)])
    sign=None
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
            if sign is not None:np.testing.assert_array_equal(m['sign'],sign)
            sign=m['sign'].copy()
            gene=c[:,np.r_[m['I'],m['L']]].astype('int32').toarray()
            raw,D,G,C=prepare(c,m['background'],int(m['target'].item()),m['I'],m['L'],m['sign'],mods)
        for group in ('Mono','Mac'):
            keep=calls.group.values==group
            assert keep.sum()>=30
            records.append((study,key,group,raw[keep],D[keep],G[keep],C[keep],gene[keep],sign))
    assert sum(len(a[4]) for a in records)==36633
    components.run(records,names,out)
if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('folder',type=Path)
    parser.add_argument('out',type=Path)
    args=parser.parse_args()
    run(args.folder,args.out)
