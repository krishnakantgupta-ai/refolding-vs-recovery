import json, glob, os, csv, statistics as st

rows = []
for f in glob.glob("out/boltz_results_yaml/predictions/*/confidence_*.json"):
    d = json.load(open(f))
    base = os.path.basename(f)[len("confidence_"):-len(".json")]
    job, model = base.rsplit("_model_", 1)
    flat = {k: v for k, v in d.items() if isinstance(v, (int, float))}
    rows.append(dict(job=job, model=int(model), **flat))

if not rows:
    raise SystemExit("no confidence files found")

idx = {}
if os.path.exists("job_index.csv"):
    idx = {r["job"]: r for r in csv.DictReader(open("job_index.csv"))}

keys = sorted({k for r in rows for k in r} - {"job", "model"})
for r in rows:
    j = idx.get(r["job"], {})
    r["peptide"] = j.get("peptide", "")
    r["pdb"] = j.get("pdb", r["job"].split("_")[0])

with open("scores_all_models.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["job", "pdb", "peptide", "model"] + keys)
    w.writeheader(); w.writerows(rows)

# one line per job: best and mean over the 5 diffusion samples
per = {}
for r in rows:
    per.setdefault(r["job"], []).append(r)
summ = []
for job, rs in per.items():
    best = max(rs, key=lambda r: r.get("iptm", r.get("confidence_score", 0)))
    s = dict(job=job, pdb=best["pdb"], peptide=best["peptide"], n_models=len(rs))
    for k in keys:
        vals = [r[k] for r in rs if k in r]
        if vals:
            s[k + "_best"] = round(best.get(k, float("nan")), 4)
            s[k + "_mean"] = round(st.mean(vals), 4)
    summ.append(s)
summ.sort(key=lambda s: -s.get("iptm_best", 0))

cols = ["job", "pdb", "peptide", "n_models"] + [k + sfx for k in keys for sfx in ("_best", "_mean")]
with open("scores.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore")
    w.writeheader(); w.writerows(summ)

print(f"{len(rows)} model records over {len(per)} complexes")
print(f"{'job':16s} {'iptm':>7s} {'plddt':>7s}  peptide")
for s in summ:
    print(f"{s['job']:16s} {s.get('iptm_best', 0):7.3f} {s.get('complex_plddt_best', 0):7.3f}  {s['peptide']}")
