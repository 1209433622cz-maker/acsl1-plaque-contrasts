"""Optional checks using locally obtained, harmonized inputs. See METHODS.md."""
from math import isfinite, log1p, expm1, log2
from collections import defaultdict
from statistics import mean

def check(flag, msg):
    if not flag:
        raise ValueError(msg)

def bh(p):
    """Benjamini-Hochberg adjustment on a dictionary of valid tests."""
    result, q = {}, 1.0
    for j, k in enumerate(sorted(p, key=p.get, reverse=True)):
        check(0 <= p[k] <= 1, "invalid test")
        q = min(q, p[k] * len(p)/(len(p)-j))
        result[k] = q
    return result

def responses(rows):
    """Input one differential result per tested feature. Null P = unevaluable."""
    rows = list(rows)
    p = {r["feature"]:float(r["p"]) for r in rows if r["p"] is not None}
    check(len(set(r["feature"] for r in rows))==len(rows), "duplicate feature")
    q = bh(p)
    hits = [r for r in rows if q.get(r["feature"],1)<.05]
    genes = [r["symbol"] for r in hits if r["symbol"]]
    check(len(genes)==len(set(genes)), "ambiguous gene")
    return dict(valid=len(q), hits=len(hits), mapped=sorted(genes))

def screen(rows):
    """Screen records need unique entry keys. Map to candidate genes separately."""
    rows = list(rows)
    p = {r["entry"]:float(r["p"]) for r in rows}
    check(len(rows)==len(p), "duplicate entry")
    return bh(p)

def combined(arterial, knockout):
    """Holm-adjust the larger P across all candidates after gene alignment."""
    p = {k:max(v,knockout.get(k,1)) for k,v in arterial.items()}
    check(all(0<=v<=1 for v in list(arterial.values())+list(knockout.values())), "P range")
    out, high = {}, 0.0
    for i,k in enumerate(sorted(p,key=p.get)):
        high = max(high, p[k]*(len(p)-i))
        out[k] = min(1.0,high)
    return out

def detect(x,n,depth=500):
    """Hypergeometric probability of at least one captured target."""
    check(0<=x<=n and 0<depth<=n, "invalid UMI counts")
    if n-x<depth:
        return 1.0
    # P(no target) = C(n-depth,x) / C(n,x)
    return -expm1(sum(log1p(-depth/(n-i)) for i in range(x)))

def atlas(records, labels):
    """Join retained atlas identities/coordinates to counts within RNA record.
    Inputs are iterables of dicts. No original barcodes appear in the output.
    """
    raw = {}
    for r in records:
        k = (r["unit"],r["key"])
        check(k not in raw, "duplicate count key")
        raw[k] = r
    groups = defaultdict(list)
    coords, seen = [], set()
    for r in labels:
        u,k = r["unit"],(r["unit"],r["key"])
        check(k not in seen and k in raw, "duplicate or unmatched label")
        seen.add(k)
        a = raw[k]
        x,n = int(a["target"]),int(a["total"])
        check(n>0 and 0<=x<=n and isfinite(float(r["x"])) and isfinite(float(r["y"])), "cell input")
        if r["study"]=="Dib" and (int(a["genes"])<=500 or 20*int(a["mito"])>=n):
            continue
        groups[u,r["cell"]].append((x,n))
        coords.append((u,r["cell"],r["x"],r["y"],log1p(1e4*x/n)))
    out = {}
    for k,group in groups.items():
        x,n = map(sum,zip(*group))
        eligible = [(a,b) for a,b in group if b>=500]
        out[k] = dict(cells=len(group),target=x,total=n,detected=sum(a>0 for a,b in group),
                      fraction=log2(1+1e6*x/n), depth_n=len(eligible),
                      depth_detected=sum(a>0 for a,b in eligible),
                      expected_detection=mean(detect(a,b) for a,b in eligible) if eligible else None,
                      expected_count=mean(500*a/b for a,b in eligible) if eligible else None)
    return coords,out
