"""Contre-exemple a l'enonce general T* (departs et arrivees quelconques), graphe a 5 sommets, boucle partout.
aretes 1>a>b>c>4 et 1>4. Un point (v,t) a la fois depart et arrivee interdit ce point aux autres chemins.
1) determinant symbolique (coefficients constants) = 0 ; 2) coefficients variables avec le temps : non nul, donc un systeme de chemins existe.
Attendu : constant 0 / variable non nul, pour les deux versions."""
import sympy as sp, random
random.seed(1); P=2**61-1
def path_matrix(n,edges,S,F,L,w):
    M=[]
    for (v,s) in S:
        x={v:1}; row=[0]*len(F)
        for t in range(s,L+1):
            for j,(f,k) in enumerate(F):
                if k==t: row[j]=x.get(f,0)
            y={}
            for a,b in edges:
                if a in x: y[b]=y.get(b,0)+x[a]*w(a,b,t)
            x=y
        M.append(row)
    return M
def rankp(M):
    M=[[int(a)%P for a in r] for r in M];r=0
    for c in range(len(M[0])):
        p=next((i for i in range(r,len(M)) if M[i][c]),None)
        if p is None: continue
        M[r],M[p]=M[p],M[r];iv=pow(M[r][c],-1,P)
        for i in range(r+1,len(M)):
            f=M[i][c]*iv%P
            M[i]=[(a-f*b)%P for a,b in zip(M[i],M[r])]
        r+=1
    return r
V=['1','a','b','c','4']; E=[('1','a'),('a','b'),('b','c'),('c','4'),('1','4')]+[(v,v) for v in V]
used={('1',t) for t in range(6)}|{('a',1),('b',2),('c',3),('4',4),('a',3),('b',4),('c',5),('4',6)}
dele=[(v,t) for v in V for t in range(7) if (v,t) not in used]
S=[('1',0),('1',3)]+dele; F=[('4',4),('4',6)]+dele
sym={e:sp.Symbol('w_%s%s'%e) for e in E}
M=sp.Matrix(path_matrix(5,E,S,F,6,lambda a,b,t:sym[a,b]))
# reduction symbolique : complement de Schur par ordre de temps
print('T* : taille',len(S),' det constant (symbolique) =',sp.expand(M.det(method='berkowitz')))
W={}
def var(a,b,t): return W.setdefault((a,b,t),random.randrange(1,P))
print('T* : rang avec coefficients variables =',rankp(path_matrix(5,E,S,F,6,var)),'/',len(S))
# version « tous les sommets au temps 0 + departs retardes, arrivees = segments initiaux absorbants »
V2=V+['o'+v for v in '1abc']; E2=E+[(v,'o'+v) for v in '1abc']+[('o'+v,'o'+v) for v in '1abc']
lam={'4':7,'o1':8,'oa':8,'ob':8,'oc':8}
def term(M_edges):  # les creneaux sont absorbants
    return lambda w: (lambda a,b,t: 0 if t<lam.get(a,0) else w(a,b,t))
slots=[(o,k) for o in lam for k in range(lam[o])]
starts=set((v,0) for v in V2)|{('1',3)}
need={('4',4),('4',6)}
for v in 'abc':
    for t in range(7):
        if (v,t) not in used: starts.add((v,t)); need.add(('o'+v,t+1))
starts|={s for s in slots if s not in need}
# ('1',6) bloque aussi
starts.add(('1',6)); need.add(('o1',7)); starts.discard(('o1',7))
starts=sorted(starts)
print('version V x 0 + retards :',len(starts),'departs,',len(slots),'creneaux')
C={}
def const(a,b,t): return C.setdefault((a,b),random.randrange(1,P))
W.clear()
for name,w in (('constants',const),('variables',var)):
    print('  rang, coefficients',name,'=',rankp(path_matrix(9,E2,starts,slots,8,term(E2)(w))))
