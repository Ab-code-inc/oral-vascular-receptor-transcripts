"""Reconcile paired measurements with D5 and the distributed donor-level summaries.
Run from this folder with the external study data ZIP as argument.
"""
from pathlib import Path
import csv, io, statistics, sys, zipfile, subprocess
if not __debug__:
    raise RuntimeError("Assertions required. Run without optimisation.")
def get(name):
    with open(name,encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))
def d5(key):
    with zipfile.ZipFile(sys.argv[1]) as z:
        return list(csv.DictReader(io.StringIO(z.read("D5_Additional_source_tables/"+key+".csv").decode("utf-8-sig"))))
def close(a,b):
    assert abs(float(a)-float(b)) < 1e-7,(a,b)
def signs(v):
    return (len(v),sum(x>1e-8 for x in v),sum(abs(x)<=1e-8 for x in v))
def out(label,v):
    print(label,"n / positive / tied",*signs(v),"median",format(statistics.median(v),".4f"))
subprocess.run([sys.executable,"-B","verify.py"],cwd="depth",check=True)
p=get("depth/paired.csv")
a=get("atlas/paired_counts.csv")
assert len(p)==160 and len(a)==98
for r in a:
    assert r["eligible"]=="True"
    for gene,first,second,k in [("r1","mural","endothelial","r1_mural_minus_endothelial_pp"),("r23","endothelial","mural","r23_endothelial_minus_mural_pp")]:
        pct=lambda c:100*float(r[c+"_"+gene])/int(r[c+"_cells"])
        close(pct(first)-pct(second),r[k])
for s in get("atlas/summary.csv"):
    v=[float(r[s["endpoint"]]) for r in a if (r["group"],r["stage"])==(s["group"],s["stage"])]
    close(statistics.median(v),s["median"])
    assert signs(v)==tuple(map(int,[s["n"],s["positive"],s["tie"]]))
print("Broad atlas paired counts and all eight summaries matched.")
d={r["code"]:r for r in d5("primary/paired_depth") if r["group"]!="Pulpitis"}
assert len(d)==40
k1="R1_mural_minus_ec_pp"
k23="R23_ec_minus_mural_pp"
for r in p:
    assert r["eligible"]=="TRUE" and min(int(r["n_ec"]),int(r["n_mural"]))>=20
    close(float(r["mural_R1_pct"])-float(r["ec_R1_pct"]),r[k1])
    close(float(r["ec_R23_pct"])-float(r["mural_R23_pct"]),r[k23])
    if r["assignment"]=="original":
        ref=d[r["code"]]
        raw=r["depth"]=="raw"
        close(ref["raw" if raw else "standardised"],r[k23])
        for cl in ["ec","mural"]:
            assert ref[("n_" if raw else "eligible_")+cl]==r["n_"+cl]
print("All 40 paired codes and two depths agree with D5.")
for k in ("control","healthy"):
    r=[v for v in p if v["condition"]==k and v["assignment"]=="exclude_opposite" and v["depth"]=="expected_1000"]
    assert len(r)==(16 if k=="control" else 11)
    for gene in (k1,k23):
        out(k+" "+gene,[float(x[gene]) for x in r])
        for skip in sorted({x["cohort"] for x in r}):
            out("  omit "+skip,[float(x[gene]) for x in r if x["cohort"]!=skip])
u={(r["code"],r["cell_class"]):float(r["k2_r1"]) for r in d5("oral/02_compartment_units")}
for ca in ("original","concordant_annotation","alternative_annotation","marker_gate"):
    tab=d5("oral/04_paired_differences" if ca=="original" else "oral/11_relabelled_units")
    rows=[r for r in tab if r["cell_class"]=="Mural" and r.get("scenario",ca)==ca]
    assert len(rows)==len({r["code"]for r in rows})
    if ca=="original":
        primary={r["code"]:r for r in rows}
        controls=[r["code"]for r in rows if r["condition"]=="control"]
        assert len(controls)==16
        k2=[u[c,"Mural"]-u[c,"Endothelial"] for c in controls]
        assert signs(k2)[1]==9
        out("Control R1 at two counts",k2)
    for group,rr in [("all",rows),("controls",[r for r in rows if r["condition"]=="control"])]:
        r1=[-float(r["r1"]) for r in rr]
        r23=[float(r["am"]) for r in rr]
        out(ca+" "+group+" R1",r1)
        out(ca+" "+group+" R23",r23)
        if ca=="marker_gate":
            before=[primary[r["code"]] for r in rr]
            assert all(float(r["r1"])<0 and float(r["am"])>0 for r in before)
            assert min(r23)>0 and signs(r1)==((15,10,4) if group=="all" else (9,7,2))
print("All assignment and threshold checks passed.")
