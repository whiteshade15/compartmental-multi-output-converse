import sys; ARGS=sys.argv[:]; sys.argv=["x","0","0"]
exec(open('t2.py').read().replace("run(int(sys.argv[1]),int(sys.argv[2]))",""))
import random
random.seed(int(ARGS[1])); tested=fail=ties=0
for it in range(int(ARGS[2])):
    n=random.randint(3,8); k=random.randint(1,n-1)
    outs=random.sample(range(n),k)
    cuts=sorted(random.sample(range(1,n),k-1)); parts=[b-a for a,b in zip([0]+cuts,cuts+[n])]
    lam=[0]*n
    for o,pp in zip(outs,parts): lam[o]=pp
    edges=[(a,b) for a in range(n) for b in range(n) if a!=b and random.random()<random.choice([0.2,0.3,0.45])]
    if not matching(n,edges,lam): continue
    tested+=1; found=False
    for v in range(n):
        if lam[v]!=0: continue
        hs=[(lam[o]-dist_to(n,edges,o)[v],o) for o in range(n) if lam[o]>0 and dist_to(n,edges,o)[v] is not None]
        if not hs: continue
        h=max(hs)[0]
        for hv,o in hs:
            if hv!=h: continue
            keep=[u for u in range(n) if u!=v]; idx={u:t for t,u in enumerate(keep)}
            e2=[(idx[a],idx[b]) for a,b in edges if a!=v and b!=v]
            l2=[lam[u] for u in keep]; l2[idx[o]]-=1
            if matching(n-1,e2,l2): found=True; break
        if found: break
    fail+= not found
print('instances with matching',tested,'Lemma4 failures',fail)
