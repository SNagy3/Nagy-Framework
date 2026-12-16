import json, csv
edges=[]
with open("ALL_DATA.jsonl","r",encoding="utf-8-sig") as f:
    for line in f:
        r=json.loads(line)
        if "parent_id" in r and "child_id" in r:
            edges.append(r)

with open("edges_for_gephi.csv","w",newline="",encoding="utf-8") as f:
    w=csv.DictWriter(f, fieldnames=["parent_id","child_id","source_file"])
    w.writeheader()
    w.writerows(edges)
print("Wrote edges_for_gephi.csv")