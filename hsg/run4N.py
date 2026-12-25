"""run4N.py -- drive the proofs for the 26 extreme 4 x N matrices (hsg/out/rays4_classes.json).
usage (from the repository root): python hsg/run4N.py main SIGMA0 [first last]   |   python hsg/run4N.py lemma SIGMA1 [first last]
Writes hsg/out/4N/class<k>_<mode>_<sigma>.txt .  main uses build/bnb_ivm (8 threads); lemma runs hsg/lemma2.py."""
import json, sys, subprocess, numpy as np, os, time
PY = sys.executable
cl = json.load(open("hsg/out/rays4_classes.json")); mode, sg = sys.argv[1], sys.argv[2]
lo = int(sys.argv[3]) if len(sys.argv) > 3 else 0; hi = int(sys.argv[4]) if len(sys.argv) > 4 else len(cl) - 1
for k in range(lo, hi + 1):
    M = np.array(cl[k]["cols"]).T; beta = cl[k]["beta"]; out = f"hsg/out/4N/class{k:02d}_{mode}_{sg}.txt"; t0 = time.time()
    if mode == "main": cmd = ["nice", "./build/bnb_ivm", str(M.shape[1])] + [str(int(v)) for v in M.flatten()] + [str(beta), sg, "8"]; cwd = "."
    else: cmd = ["nice", PY, "-W", "ignore", "lemma2.py", json.dumps(M.tolist()), str(beta), sg]; cwd = "hsg"
    r = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True); open(out, "w").write(r.stdout + r.stderr)
    last = (r.stdout.strip().splitlines() or ["(no output)"])[-1]
    print(f"class {k:02d} cols {M.shape[1]} beta {beta}: {last[:150]}  [{time.time()-t0:.0f}s]", flush=True)
