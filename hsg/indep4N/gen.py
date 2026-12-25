# for every class with >=4 columns: tight faces (exact), model constants via ./modelprove, write class files for thinN
import json, subprocess, time, sys
from concurrent.futures import ThreadPoolExecutor
import faces4N
cls=json.load(open("classes_indexed.json"))
data={}; models={}
for c in cls:
    if len(c["cols"])<4: continue
    M,beta,faces=faces4N.analyse(c["cols"]); data[c["idx"]]=(M,beta,faces,len(c["cols"]))
    for f in faces:
        k=faces4N.model_of(f)
        if k: models[k]=None
def run(k):
    g,cols=k; args=[str(len(g)),str(len(cols))]+[str(v) for v in g]+[str(v) for c in cols for v in c]
    t=time.time(); r=subprocess.run(["nice","./modelprove"]+args,capture_output=True,text=True)
    res=[l for l in r.stdout.splitlines() if l.startswith("RESULT")][0].split()[1]
    return k,res,"### modelprove "+" ".join(args)+"   (%.1f s)\n"%(time.time()-t)+r.stdout+r.stderr+"\n"
log=open("models_out.txt","w")
with ThreadPoolExecutor(int(sys.argv[1]) if len(sys.argv)>1 else 3) as ex:
    for k,res,txt in ex.map(run,sorted(models,key=lambda k:(len(k[1]),len(k[0]),k))):
        models[k]=res; log.write(txt); log.flush()
json.dump([[list(k[0]),[list(c) for c in k[1]],v] for k,v in models.items()],open("models.json","w"))
for idx,(M,beta,faces,N) in data.items():
    with open("class%02d.txt"%idx,"w") as f:
        f.write("%d %d\n"%(N,beta))
        for x in range(4): f.write(" ".join(str(v) for v in M[x])+"\n")
        f.write("%d\n"%len(faces))
        for fc in faces:
            typ=[fc["sig"].get(y,0) for y in range(N)]
            gam=[fc["gam"].get(x,0) for x in range(4)]
            k=faces4N.model_of(fc)
            f.write(" ".join(map(str,fc["pat"]))+"  "+" ".join(map(str,typ))+"  "+" ".join(map(str,gam))+"  "+(models[k] if k else "0.0")+"\n")
print("models proved:",len(models),"failed:",sum(1 for v in models.values() if v=="inf"))
