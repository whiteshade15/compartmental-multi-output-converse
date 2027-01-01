import sys; ARGS=sys.argv[:]; sys.argv=["x","0","0"]
exec(open('t2.py').read().replace("run(int(sys.argv[1]),int(sys.argv[2]))",""))
import random
def interp(xs,ys):
    # coefficients of poly through points mod P (Newton -> monomial)
    n=len(xs); coef=[0]*n
    for i in range(n):
        num=[1]; den=1
        for j in range(n):
            if j==i: continue
            num=[( (num[k-1] if k>0 else 0) - xs[j]*(num[k] if k<len(num) else 0))%P for k in range(len(num)+1)]
            den=den*(xs[i]-xs[j])%P
        f=ys[i]*pow(den,-1,P)%P
        for k in range(n): coef[k]=(coef[k]+f*num[k])%P
    return coef
random.seed(int(ARGS[1])); ok=bad=ties=nz=0
for it in range(int(ARGS[2])):
    n=random.randint(2,8); k=random.randint(1,n-1)
    outs=random.sample(range(n),k)
    cuts=sorted(random.sample(range(1,n),k-1)); parts=[b-a for a,b in zip([0]+cuts,cuts+[n])]
    lam=[0]*n
    for o,pp in zip(outs,parts): lam[o]=pp
    p=random.choice([0.2,0.35,0.5])
    edges=[(a,b) for a in range(n) for b in range(n) if a!=b and random.random()<p]
    v=random.choice([u for u in range(n) if lam[u]==0])
    A=randA(n,edges)
    xs=[random.randrange(P) for _ in range(n+1)]; ys=[]
    for x in xs:
        A[v][v]=x; ys.append(det(Mlam(A,lam)[0]))
    coef=interp(xs,ys)
    dv=dist_to  # distances v->o
    h=None; arg=[]
    for o in outs:
        d=dist_to(n,edges,o)[v]
        if d is None: continue
        val=lam[o]-d
        if h is None or val>h: h=val; arg=[o]
        elif val==h: arg.append(o)
    if h is None or h<=0:
        good = all(c==0 for c in coef)
    else:
        t=h-1
        good = all(c==0 for c in coef[t+1:])
        rows,labels=Mlam(A,lam)
        B=[[A[i][j] if i!=j else 0 for j in range(n)] for i in range(n)]
        s=0
        for o in arg:
            d=lam[o]-h
            # c_o = (B^d)_{o v}
            r=[1 if j==o else 0 for j in range(n)]
            for _ in range(d): r=matmul_row(r,B)
            c=r[v]
            i=labels.index((o,lam[o]-1))
            # minor: delete row i, column v, with A' (G-v): rows e_o' A'^k'
            keep=[u for u in range(n) if u!=v]
            Ap=[[A[a][b] for b in keep] for a in keep]
            lam2=[lam[u] for u in keep]; lam2[keep.index(o)]-=1
            m=det(Mlam(Ap,lam2)[0])
            s=(s+(-1)**(i+v)*c*m)%P
        good = good and coef[t]==s
        ties+= len(arg)>1; nz+= s!=0
    ok+=good; bad+= not good
    if not good: print('BAD',n,edges,lam,v)
print('ok',ok,'bad',bad,'ties',ties,'nonzero leading',nz)
