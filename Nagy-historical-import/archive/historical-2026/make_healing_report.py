import json, re, csv

INFILE = "ALL_DATA.jsonl"

def run_id(sf):
    return re.sub(r'_(nodes|edges)\.csv$', '', sf)

def infer_type(r):
    return "edge" if ("parent_id" in r or "child_id" in r) else "node"

rows=[]
with open(INFILE,"r",encoding="utf-8-sig") as f:
    for line in f:
        line=line.strip()
        if line:
            rows.append(json.loads(line))

nodes=[r for r in rows if infer_type(r)=="node"]
edges=[r for r in rows if infer_type(r)=="edge"]

# add run_id
for r in nodes: r["run_id"]=run_id(r["source_file"])
for r in edges: r["run_id"]=run_id(r["source_file"])

# group nodes by run_id
runs={}
for r in nodes:
    rid=r["run_id"]
    runs.setdefault(rid, []).append(r)

def to_bool(x):
    if isinstance(x,bool): return x
    return str(x).strip().lower()=="true"

report=[]
for rid,ns in runs.items():
    ms=sorted(set(int(n["m"]) for n in ns))
    base_m=min(ms)
    max_m=max(ms)
    # dangerous at base
    d0=sum(1 for n in ns if int(n["m"])==base_m and to_bool(n["dangerous"]))
    # last dangerous m
    danger_ms=[int(n["m"]) for n in ns if to_bool(n["dangerous"])]
    last_danger=max(danger_ms) if danger_ms else ""
    # first fully safe m (danger count==0)
    first_safe=""
    for m in range(base_m, max_m+1):
        if sum(1 for n in ns if int(n["m"])==m and to_bool(n["dangerous"]))==0:
            first_safe=m
            break
    # terminal cycles at top level
    top=[n for n in ns if int(n["m"])==max_m]
    terminal=sorted(set(str(n.get("cycle","")) for n in top if n.get("cycle") is not None))

    report.append({
        "run_id": rid,
        "base_m": base_m,
        "max_m": max_m,
        "dangerous_at_base": d0,
        "last_dangerous_m": last_danger,
        "first_fully_safe_m": first_safe,
        "terminal_cycles_at_max_m": "|".join(terminal),
        "node_rows": len(ns),
        "edge_rows": sum(1 for e in edges if e["run_id"]==rid),
    })

# write report
with open("healing_report.csv","w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f, fieldnames=list(report[0].keys()))
    w.writeheader()
    w.writerows(sorted(report, key=lambda r:(r["base_m"], r["run_id"])))

print("Wrote healing_report.csv")
print(f"nodes={len(nodes)} edges={len(edges)} total={len(rows)}")