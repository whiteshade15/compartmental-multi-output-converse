import sys; sys.argv=['x','0','0']
exec(open('t2.py').read().replace("run(int(sys.argv[1]),int(sys.argv[2]))",""))
import random
# Example 5.5: path 1->2->3, lam (0,0,3): det = a32 a21 a32 nonzero, matching exists
print(matching(3,[(0,1),(1,2)],[0,0,3]), det(Mlam(randA(3,[(0,1),(1,2)]),[0,0,3])[0])!=0)
print(matching(3,[(0,2),(1,2)],[0,0,3]), det(Mlam(randA(3,[(0,2),(1,2)]),[0,0,3])[0])!=0)
# general lambda: Thm 5.14 direction and conjecture
random.seed(5); cnt=[0,0,0,0]; import time; t=time.time()
for it in range(20000):
    n=random.randint(2,8); k=random.randint(1,n-1)
    outs=random.sample(range(n),k)
    # random composition of n into k positive parts
    cuts=sorted(random.sample(range(1,n),k-1)); parts=[b-a for a,b in zip([0]+cuts,cuts+[n])]
    lam=[0]*n
    for o,pp in zip(outs,parts): lam[o]=pp
    p=random.choice([0.15,0.3,0.5])
    edges=[(a,b) for a in range(n) for b in range(n) if a!=b and random.random()<p]
    m=matching(n,edges,lam); dz=det(Mlam(randA(n,edges),lam)[0])!=0 or det(Mlam(randA(n,edges),lam)[0])!=0
    cnt[2*m+dz]+=1
print('nomatch&det0, nomatch&det!=0, match&det0, match&det!=0:',cnt, time.time()-t)
