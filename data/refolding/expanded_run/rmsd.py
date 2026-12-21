import os, glob, json, csv, sys
import numpy as np

CRYSTAL   = "6SYI.pdb"
PRED_ROOT = glob.glob("out/boltz_results_*/predictions")[0]
CUTOFF    = 10.0          # A, target residues near the crystal peptide
PEP_CHAIN, TGT_CHAIN = "B", "A"

def seqres(path):
    s = {}
    for line in open(path):
        if line.startswith("SEQRES"):
            s.setdefault(line[11], []).extend(line[19:].split())
    return s

def ca_list(path, chain):
    out, seen = [], set()
    for line in open(path):
        if line.startswith("ATOM") and line[12:16].strip() == "CA" and line[21] == chain:
            key = line[22:27]
            if key in seen: continue
            seen.add(key)
            out.append((key.strip(), line[17:20].strip(),
                        np.array([float(line[30:38]), float(line[38:46]), float(line[46:54])])))
    return out

def map_to_seqres(observed, ref):
    idx, m = 0, {}
    for resnum, resname, _ in observed:
        while idx < len(ref) and ref[idx] != resname:
            idx += 1
        if idx >= len(ref):
            raise RuntimeError("cannot place %s %s" % (resnum, resname))
        m[resnum] = idx
        idx += 1
    return m

def kabsch(P, Q):
    """rotation+translation mapping P onto Q"""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc

sr   = seqres(CRYSTAL)
caA  = ca_list(CRYSTAL, TGT_CHAIN)
caB  = ca_list(CRYSTAL, PEP_CHAIN)
mapA = map_to_seqres(caA, sr[TGT_CHAIN])

pep_xyz = np.array([x[2] for x in caB])
near = [(rn, xyz) for rn, _, xyz in caA
        if np.min(np.linalg.norm(pep_xyz - xyz, axis=1)) <= CUTOFF]
near_idx = [mapA[rn] for rn, _ in near]
near_xyz = np.array([x for _, x in near])
print("crystal: %d target CA within %.0f A, peptide %d residues"
      % (len(near), CUTOFF, len(caB)))

rows = []
for d in sorted(os.listdir(PRED_ROOT)):
    pdir = os.path.join(PRED_ROOT, d)
    if not os.path.isdir(pdir): continue
    for f in sorted(glob.glob(os.path.join(pdir, "*_model_*.pdb"))):
        model = int(f.rsplit("_model_", 1)[1].split(".")[0])
        pa, pb = ca_list(f, TGT_CHAIN), ca_list(f, PEP_CHAIN)
        if len(pa) != len(sr[TGT_CHAIN]) or len(pb) != len(caB):
            print("  skip %s: chains %d/%d" % (os.path.basename(f), len(pa), len(pb)))
            continue
        pa_xyz = np.array([x[2] for x in pa])          # ordinal == SEQRES index
        pb_xyz = np.array([x[2] for x in pb])
        R, t = kabsch(pa_xyz[near_idx], near_xyz)
        site = np.sqrt(np.mean(np.sum(((pa_xyz[near_idx] @ R.T + t) - near_xyz) ** 2, 1)))
        pep  = np.sqrt(np.mean(np.sum(((pb_xyz @ R.T + t) - pep_xyz) ** 2, 1)))
        cj = os.path.join(pdir, "confidence_%s_model_%d.json" % (d, model))
        conf = json.load(open(cj)) if os.path.exists(cj) else {}
        rows.append(dict(job=d, model=model,
                         peptide_rmsd=round(float(pep), 3),
                         site_rmsd=round(float(site), 3),
                         iptm=conf.get("iptm"),
                         confidence_score=conf.get("confidence_score"),
                         complex_plddt=conf.get("complex_plddt")))

if not rows:
    sys.exit("no predictions parsed")
with open("rmsd_all_models.csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print("wrote rmsd_all_models.csv: %d rows, %d complexes"
      % (len(rows), len({r["job"] for r in rows})))
