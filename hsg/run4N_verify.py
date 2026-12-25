"""run4N_verify.py -- independent Python re-proof (hsg/verify_iv.py main) of the main region for the extreme 4 x N classes.
usage (repository root): python hsg/run4N_verify.py SIGMA0 first last"""
import json, sys, subprocess, numpy as np, time
cl = json.load(open("hsg/out/rays4_classes.json")); sg = sys.argv[1]
for k in range(int(sys.argv[2]), int(sys.argv[3]) + 1):
    M = np.array(cl[k]["cols"]).T; t0 = time.time()
    r = subprocess.run(["nice", sys.executable, "hsg/verify_iv.py", "main", json.dumps(M.tolist()), str(cl[k]["beta"]), sg], capture_output=True, text=True)
    open(f"hsg/out/4N/class{k:02d}_verifymain_{sg}.txt", "w").write(r.stdout + r.stderr)
    print(f"class {k:02d}: {(r.stdout.strip().splitlines() or ['(no output) ' + r.stderr[-200:]])[-1][:170]}  [{time.time()-t0:.0f}s]", flush=True)
