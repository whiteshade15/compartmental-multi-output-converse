import random, sys
from collections import deque
P=(1<<61)-1
def det(M):
    M=[r[:] for r in M]; n=len(M); d=1
    for c in range(n):
        p=next((i for i in range(c,n) if M[i][c]%P),None)
        if p is None: return 0
        if p!=c: M[c],M[p]=M[p],M[c]; d=-d
        d=d*M[c][c]%P; iv=pow(M[c][c],-1,P)
        for i in range(c+1,n):
            f=M[i][c]*iv%P
            if f:
                Mc=M[c]; M[i]=[(a-f*b)%P for a,b in zip(M[i],Mc)]
    return d%P
def matmul_row(r,A):
    n=len(A); return [sum(r[k]*A[k][j] for k in range(n))%P for j in range(n)]
def Mlam(A,lam):
    # rows e_o A^k, o in order, k increasing
    n=len(A); rows=[];labels=[]
    for o in range(n):
        r=[1 if j==o else 0 for j in range(n)]
        for k in range(lam[o]):
            rows.append(r); labels.append((o,k)); r=matmul_row(r,A)
    return rows,labels
def matching(n,edges,lam):
    # paper's G_lambda: time t=level-1, sources (v,0) lam_v=0, terminals (o,t) 1<=t<lam_o,
    # edges out of (u,t) only if lam_u<=t ; edges u->w in G and waiting u->u
    g=max(lam); T=g
    def vid(u,t,side): return 2+2*(u*T+t)+side
    NV=2+2*n*T; cap={}; adj=[[] for _ in range(NV)]
    def add(a,b):
        if (a,b) not in cap: adj[a].append(b); adj[b].append(a); cap[(a,b)]=0; cap.setdefault((b,a),0)
        cap[(a,b)]+=1
    succ=[[u] for u in range(n)]
    for (a,b) in edges: succ[a].append(b)
    for u in range(n):
        for t in range(T):
            add(vid(u,t,0),vid(u,t,1))
            if t==0 and lam[u]==0: add(0,vid(u,t,0))
            if 1<=t<lam[u]: add(vid(u,t,1),1)
            if lam[u]<=t and t+1<T:
                for w in succ[u]: add(vid(u,t,1),vid(w,t+1,0))
    flow=0
    while True:
        prev={0:None}; q=deque([0])
        while q and 1 not in prev:
            x=q.popleft()
            for y in adj[x]:
                if y not in prev and cap[(x,y)]>0: prev[y]=x; q.append(y)
        if 1 not in prev: break
        y=1
        while prev[y] is not None:
            x=prev[y]; cap[(x,y)]-=1; cap[(y,x)]+=1; y=x
        flow+=1
    return flow==sum(1 for l in lam if l==0)
def dist_to(n,edges,O):
    rad=[[] for _ in range(n)]
    for a,b in edges: rad[b].append(a)
    d=[None]*n; d[O]=0; q=deque([O])
    while q:
        x=q.popleft()
        for y in rad[x]:
            if d[y] is None: d[y]=d[x]+1; q.append(y)
    return d
def randA(n,edges):
    A=[[0]*n for _ in range(n)]
    for a,b in edges: A[b][a]=random.randrange(1,P)
    for v in range(n): A[v][v]=random.randrange(1,P)
    return A
def run(cases,seed):
    random.seed(seed); stats={'agree':0,'relay':0,'match':0,'nomatch':0}
    for it in range(cases):
        n=random.randint(2,9); N=random.randint(1,n-1); m1=n-1-N
        perm=list(range(n)); random.shuffle(perm)
        O=perm[0]; ones=perm[1:1+m1]; R=perm[1+m1:]
        lam=[0]*n; lam[O]=N+1
        for o in ones: lam[o]=1
        p=random.choice([0.15,0.25,0.4,0.6])
        edges=set((a,b) for a in range(n) for b in range(n) if a!=b and random.random()<p)
        # force relays through order-1 outputs sometimes
        if ones and random.random()<0.5:
            for _ in range(random.randint(1,3)):
                o=random.choice(ones); v=random.choice(R)
                edges.add((v,o)); edges.add((o,O))
                if random.random()<0.5: edges.discard((v,O))
        edges=sorted(edges)
        d=dist_to(n,edges,O); dl=[d[v] for v in R]
        b = all(x is not None for x in dl) and all(x<=i+1 for i,x in enumerate(sorted(dl)))
        a = matching(n,edges,lam)
        rows,_=Mlam(randA(n,edges),lam)
        c = det(rows)!=0 or det(Mlam(randA(n,edges),lam)[0])!=0
        # relay: some v in R all of whose shortest paths... simpler: some shortest path passes an order-1 output
        dd=[dist_to(n,edges,o) for o in range(n)]
        relay=any(d[v] is not None and any(dd[o][v] is not None and d[o] is not None and dd[o][v]+d[o]==d[v] for o in ones) for v in R)
        stats['relay']+=relay
        if a==b==c: stats['agree']+=1
        else: print('MISMATCH',n,edges,lam,a,b,c); 
        stats['match' if a else 'nomatch']+=1
    print(cases,stats)
run(int(sys.argv[1]),int(sys.argv[2]))
