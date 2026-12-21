import os, glob, json, csv, difflib
import numpy as np

SPEC = {"5VLI": dict(tgt=["A","B"], pep="C"),
        "3CM8": dict(tgt=["A"],     pep="B"),
        "6SYI": dict(tgt=["A"],     pep="B")}
AA = {'ALA':'A','ARG':'R','ASN':'N','ASP':'D','CYS':'C','GLN':'Q','GLU':'E','GLY':'G',
      'HIS':'H','ILE':'I','LEU':'L','LYS':'K','MET':'M','PHE':'F','PRO':'P','SER':'S',
      'THR':'T','TRP':'W','TYR':'Y','VAL':'V'}

def ca(path, chain):
    """ordered list of (aa, resnum, xyz)"""
    out, seen = [], set()
    for line in open(path):
        if line[:4] == "ATOM" and line[12:16].strip() == "CA" and line[21] == chain:
            k = line[22:27]
            if k in seen: continue
            seen.add(k)
            out.append((AA.get(line[17:20].strip(), "X"), k.strip(),
                        np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return out

def align(a, b):
    sa = "".join(x[0] for x in a); sb = "".join(x[0] for x in b)
    pairs = []
    for i, j, n in difflib.SequenceMatcher(None, sa, sb, autojunk=False).get_matching_blocks():
        pairs += [(i + k, j + k) for k in range(n)]
    return pairs

def kabsch(P, Q):
    pc, qc = P.mean(0), Q.mean(0)
    U, S, Vt = np.linalg.svd((P - pc).T @ (Q - qc))
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc

ROOT = glob.glob("out/boltz_results_*/predictions")[0]
rows = []
for d in sorted(os.listdir(ROOT)):
    pdir = os.path.join(ROOT, d)
    if not os.path.isdir(pdir): continue
    pdb = d.split("_")[0].upper()
    if pdb not in SPEC: continue
    s = SPEC[pdb]
    cpep = ca(pdb + ".pdb", s["pep"])
    cxyz = np.array([x[2] for x in cpep])
    for f in sorted(glob.glob(os.path.join(pdir, "*_model_*.pdb"))):
        model = int(f.rsplit("_model_", 1)[1].split(".")[0])
        CT, PT = [], []
        for ch in s["tgt"]:
            cc, pp = ca(pdb + ".pdb", ch), ca(f, ch)
            for i, j in align(cc, pp):                 # target: sequence alignment
                if np.min(np.linalg.norm(cxyz - cc[i][2], axis=1)) <= 10.0:
                    CT.append(cc[i][2]); PT.append(pp[j][2])
        ppep = ca(f, s["pep"])
        if len(CT) < 3 or not ppep: continue
        CT, PT = np.array(CT), np.array(PT)
        R, t = kabsch(PT, CT)
        site = np.sqrt(np.mean(np.sum(((PT @ R.T + t) - CT) ** 2, 1)))
        if len(ppep) == len(cpep):                     # peptide: by position
            ci = pj = list(range(len(cpep)))
            how = "position"
        else:                                          # else by residue number
            cn = {x[1]: i for i, x in enumerate(cpep)}
            pn = {x[1]: j for j, x in enumerate(ppep)}
            common = sorted(set(cn) & set(pn), key=lambda r: cn[r])
            ci = [cn[r] for r in common]; pj = [pn[r] for r in common]
            how = "resnum"
        if not ci: continue
        pm = np.array([ppep[j][2] for j in pj]) @ R.T + t
        cm = np.array([cpep[i][2] for i in ci])
        pep = np.sqrt(np.mean(np.sum((pm - cm) ** 2, 1)))
        cj = os.path.join(pdir, "confidence_%s_model_%d.json" % (d, model))
        conf = json.load(open(cj)) if os.path.exists(cj) else {}
        rows.append(dict(job=d, pdb=pdb, model=model,
                         peptide_rmsd=round(float(pep), 3),
                         site_rmsd=round(float(site), 3),
                         n_pep=len(ci), match=how,
                         n_site=len(CT), iptm=conf.get("iptm"),
                         confidence_score=conf.get("confidence_score")))

with open("rmsd_original_run.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("wrote rmsd_original_run.csv:", len(rows), "rows,", len({r["job"] for r in rows}), "complexes")
for p in ("5VLI", "3CM8", "6SYI"):
    v = [r for r in rows if r["pdb"] == p]
    nat = [r["peptide_rmsd"] for r in v if r["job"].endswith("native")]
    des = [r["peptide_rmsd"] for r in v if not r["job"].endswith("native")]
    print("  %s  n_pep=%s match=%s | native %.2f-%.2f | designs %.2f-%.2f" %
          (p, sorted({r["n_pep"] for r in v}), sorted({r["match"] for r in v})[0],
           min(nat), max(nat), min(des), max(des)))
