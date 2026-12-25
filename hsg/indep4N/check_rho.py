# re-derive, from the class files alone, the model of each face (raw, uncanonicalised) and re-run modelprove; compare rho with the file
import subprocess, glob, sys
from concurrent.futures import ThreadPoolExecutor
jobs={}; faces=[]
for fn in sorted(glob.glob("class??.txt")):
    L=[l.split() for l in open(fn)]; N,beta=map(int,L[0]); M=[list(map(int,L[1+x])) for x in range(4)]; nf=int(L[5][0])
    for l in L[6:6+nf]:
        pat=list(map(int,l[:4])); typ=list(map(int,l[4:4+N])); gam=list(map(int,l[4+N:8+N])); rho=l[8+N]
        II=[y for y in range(N) if typ[y]==0]
        if not II: assert float(rho)==0; continue
        supp=[x for x in range(4) if pat[x] and any(M[x][y] for y in II)]
        args=(str(len(supp)),str(len(II)))+tuple(str(gam[x]) for x in supp)+tuple(str(M[x][y]*pat[x]) for y in II for x in supp)
        jobs[args]=None; faces.append((fn,tuple(pat),args,rho))
def run(a):
    r=subprocess.run(["nice","./modelprove"]+list(a),capture_output=True,text=True)
    return a,[l for l in r.stdout.splitlines() if l.startswith("RESULT")][0].split()[1]
with ThreadPoolExecutor(4) as ex:
    for a,res in ex.map(run,list(jobs)): jobs[a]=res
bad=[f for f in faces if float(jobs[f[2]])>float(f[3])]
print("faces with type-II columns:",len(faces),"distinct raw models:",len(jobs),"faces whose file rho is smaller than the re-proved rho:",len(bad),"; exactly equal:",sum(1 for f in faces if jobs[f[2]]==f[3]))
for b in bad[:10]: print(b, jobs[b[2]])
