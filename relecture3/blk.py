import sys; ARGS=sys.argv[:]; sys.argv=["x","0","0"]
exec(open('t2.py').read().replace("run(int(sys.argv[1]),int(sys.argv[2]))",""))
import random
random.seed(11); same=neg=diff=sq=0
for it in range(3000):
    n=random.randint(2,7); k=random.randint(1,n-1)
    outs=random.sample(range(n),k)
    cuts=sorted(random.sample(range(1,n),k-1)); parts=[b-a for a,b in zip([0]+cuts,cuts+[n])]
    lam=[0]*n
    for o,pp in zip(outs,parts): lam[o]=pp
    g=max(lam)
    if g<2: continue
    edges=[(a,b) for a in range(n) for b in range(n) if a!=b and random.random()<0.4]
    A=randA(n,edges)
    # rows: f_i^{(j)} for j=0..g-2 all i, and f_i^{(g-1)} for lam_i==g ; f_i^{(j)} = x_i^{(j+1)} - sum_k A_ik x_k^{(j)}
    rows=[(i,j) for j in range(g-1) for i in range(n)]+[(i,g-1) for i in range(n) if lam[i]==g]
    cols=[(i,g) for i in range(n) if lam[i]==g]+[(i,j) for j in range(g-1,0,-1) for i in range(n) if lam[i]<=j]+[(i,0) for i in range(n) if lam[i]==0]
    if len(rows)!=len(cols): print('not square',n,lam); continue
    ci={c:t for t,c in enumerate(cols)}
    M=[[0]*len(cols) for _ in rows]
    for r,(i,j) in enumerate(rows):
        if (i,j+1) in ci: M[r][ci[(i,j+1)]]=1
        for kk in range(n):
            if (kk,j) in ci: M[r][ci[(kk,j)]]=(M[r][ci[(kk,j)]]-A[i][kk])%P
    d1=det(M); d2=det(Mlam(A,lam)[0]); sq+=1
    if d1==d2: same+=1
    elif d1==(-d2)%P: neg+=1
    else: diff+=1
print('square',sq,'equal',same,'opposite',neg,'different',diff)
