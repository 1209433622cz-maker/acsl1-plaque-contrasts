"""Offline candidate prioritization and plaque record sensitivity. Python 3.10+."""
from pathlib import Path
from statistics import mean
from math import log2
import argparse
import csv
import json

def require(condition, message):
    if not condition:
        raise ValueError(message)

def read(folder, name):
    with (folder / (name + ".csv")).open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh))

def holm(p):
    running = 0.0
    out = {}
    for i, key in enumerate(sorted(p, key=p.get)):
        require(0 <= p[key] <= 1, "invalid P value")
        running = max(running, (len(p)-i)*p[key])
        out[key] = min(running, 1.0)
    return out

def candidates(rows):
    seen, first, second, extra, available, hits, p = set(), set(), set(), set(), set(), set(), {}
    for r in rows:
        k = r["gene"]
        require(k and k not in seen and r["sign"] in {"1","-1"}, "gene or direction")
        seen.add(k)
        ps = []
        for a in ("artery1","artery2"):
            v = r[a+"_p"]
            if v:
                require(0 <= float(v) <= 1, "arterial P")
                ps.append(float(v))
            for t in ("_agree","_bh"):
                require(r[a+t] in ("0","1") and (v or r[a+t]=="0"), "missing measurement")
        if len(ps)==2:
            available.add(k)
        agree = r["artery1_agree"] == r["artery2_agree"] == "1"
        p[k] = max(ps) if agree else 1.0
        require(0 <= int(r["more"]) <= 5, "additional contrasts")
        if r["artery1_agree"] == r["artery1_bh"] == "1":
            first.add(k)
            if agree and r["artery2_bh"] == "1":
                second.add(k)
                if int(r["more"]) > 0:
                    extra.add(k)
        require(r["screen"] in ("hit","other","missing"), "screen")
        if r["screen"] == "hit":
            hits.add(k)
    require(len(p)==74 and "ACSL1" in p, "candidate set")
    adjusted = holm(p)
    joint = {k for k in p if adjusted[k]<0.05}
    return dict(total=len(seen), up=sum(r["sign"]=="1" for r in rows),
                sequential=[len(first),len(second),len(extra)], measured=len(available),
                joint=len(joint), shared=sorted(joint & extra),
                sequential_only=sorted(extra-joint), joint_only=sorted(joint-extra),
                acsl1_rank=1+sum(v<p["ACSL1"] for v in p.values()),
                acsl1_adjusted=adjusted["ACSL1"], adjusted=adjusted,
                screened=sum(r["screen"]!="missing" for r in rows),
                hits=sorted(hits), intersection=sorted(hits & joint & extra))

def fraction(x,n):
    require(0 <= x <= n and n > 0, "counts")
    return log2(1+1e6*x/n)

def comparisons(paired, myeloid):
    base={r["unit"]:r for r in paired}
    require(len(base)==len(paired)==33, "paired keys")
    delta={u:fraction(int(r["mono_target"]),int(r["mono_total"])) -
             fraction(int(r["mac_target"]),int(r["mac_total"])) for u,r in base.items()}
    groups={}
    for r in myeloid:
        u,g=r["unit"],r["group"]
        require(u in base and g in {"N","Mo","M"} and (u,g) not in groups,"join key")
        c,x,t,h,n,dh=[int(r[s]) for s in ("cells","target","total","detected","depth_n","depth_detected")]
        prob,ex=float(r["expected_detection"]),float(r["expected_count"])
        require(c>=n>=30 and 0<=dh<=min(h,n) and h-dh<=c-n and 0<=h<=min(c,x) and 0<=prob<=ex<=500 and prob<=1 and t>=500*n, "support")
        if g!="N":
            prefix = "mono_" if g=="Mo" else "mac_"
            require([c,x,t]==[int(base[u][prefix+a]) for a in ("cells","target","total")],"paired mismatch")
        groups[u,g]=dict(fraction=fraction(x,t), observed=h/c, observed_eligible=dh/n, standardized=prob,
                         mean_count=x/c, total_target=x, expected_count=ex)
    ids=sorted({u for u,g in groups})
    require(len(ids)==8 and len(groups)==24, "incomplete triplets")
    atlas={u for u,r in base.items() if r["study"]!="Barcia_Duran"}
    require(len(atlas)==26 and set(ids)<=atlas, "atlas eligibility")
    def summary(values):
        return dict(n=len(values),positive=sum(x>0 for x in values),mean=mean(values))
    def subset(units):
        return summary([delta[u] for u in sorted(units)])
    d={u:{k:x-groups[u,"Mo"][k] for k,x in groups[u,"N"].items()} for u in ids}
    return dict(neutrophil_minus_monocyte={k:summary([d[u][k] for u in ids]) for k in d[ids[0]]},
                record_differences=d,
                monocyte_minus_macrophage=dict(all_records=subset(base),three_types=subset(ids),
                    below_threshold=subset(atlas-set(ids)),without_atlas=subset(set(base)-atlas),
                    omit_eight=subset(set(base)-set(ids))))

if __name__=="__main__":
    args=argparse.ArgumentParser()
    args.add_argument("directory",type=Path)
    args.add_argument("--out",type=Path)
    opts=args.parse_args()
    out=dict(candidates=candidates(read(opts.directory,"candidates")),
             plaque=comparisons(read(opts.directory,"paired"),read(opts.directory,"myeloid")))
    txt=json.dumps(out,indent=2,allow_nan=False,sort_keys=True)
    if opts.out:
        opts.out.write_text(txt+"\n",encoding="utf-8")
    else:
        print(txt)
