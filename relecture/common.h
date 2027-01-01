#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef __int128 LL;
const u64 P=(1ULL<<61)-1; 
inline u64 mul(u64 a,u64 b){return (u64)((unsigned __int128)a*b%P);} inline u64 add(u64 a,u64 b){a+=b;return a>=P?a-P:a;} inline u64 sub(u64 a,u64 b){return a>=b?a-b:a+P-b;}
u64 pw(u64 a,u64 e){u64 r=1;for(;e;e>>=1,a=mul(a,a))if(e&1)r=mul(r,a);return r;} u64 inv(u64 a){return pw(a,P-2);}
typedef vector<vector<u64>> Mat; mt19937_64 rng;
u64 rnd(){return rng()%(P-1)+1;} int ri(int n){return rng()%n;}
u64 det(Mat m){int n=m.size();u64 d=1;for(int i=0;i<n;i++){int p=i;while(p<n&&!m[p][i])p++;if(p==n)return 0;if(p!=i){swap(m[p],m[i]);d=sub(0,d);}d=mul(d,m[i][i]);u64 v=inv(m[i][i]);for(int r=i+1;r<n;r++)if(m[r][i]){u64 f=mul(m[r][i],v);for(int c=i;c<n;c++)m[r][c]=sub(m[r][c],mul(f,m[i][c]));}}return d;}
struct G{int n; vector<vector<char>> e; vector<int> lam;}; // e[v][w]: v->w
// A[w][v]; rows e_o^T A^k over alive vertices
u64 detM(const G&g,const Mat&A,const vector<int>&lam,int skip=-1){int n=g.n;vector<int>id;for(int i=0;i<n;i++)if(i!=skip)id.push_back(i);int s=0;for(int x:lam)s+=x;assert(s==(int)id.size());Mat M;
 for(int o=0;o<n;o++)if(lam[o]){assert(o!=skip);vector<u64>r(n,0);r[o]=1;for(int k=0;k<lam[o];k++){vector<u64>q;for(int i:id)q.push_back(r[i]);M.push_back(q);if(k+1<lam[o]){vector<u64>z(n,0);for(int w:id)if(r[w])for(int v:id)if(A[w][v])z[v]=add(z[v],mul(r[w],A[w][v]));r=z;}}}
 return det(M);}
const int INF=1e6;
vector<vector<int>> dists(const G&g){int n=g.n;vector<vector<int>>d(n,vector<int>(n,INF));for(int i=0;i<n;i++){d[i][i]=0;for(int j=0;j<n;j++)if(i!=j&&g.e[i][j])d[i][j]=1;}for(int k=0;k<n;k++)for(int i=0;i<n;i++)for(int j=0;j<n;j++)d[i][j]=min(d[i][j],d[i][k]+d[k][j]);return d;}
vector<int> hs(const G&g,const vector<vector<int>>&d){vector<int>h(g.n,-INF);for(int v=0;v<g.n;v++)for(int o=0;o<g.n;o++)if(g.lam[o]&&d[v][o]<INF)h[v]=max(h[v],g.lam[o]-d[v][o]);return h;}
u64 cpath(const G&g,const Mat&A,const vector<vector<int>>&d,int v,int o){int L=d[v][o];vector<u64>x(g.n,0);x[v]=1;for(int s=1;s<=L;s++){vector<u64>y(g.n,0);for(int a=0;a<g.n;a++)if(x[a])for(int b=0;b<g.n;b++)if(b!=a&&g.e[a][b]&&d[b][o]==L-s)y[b]=add(y[b],mul(x[a],A[b][a]));x=y;}return x[o];}
int rowidx(const vector<int>&lam,int o){int r=0;for(int i=0;i<o;i++)r+=lam[i];return r+lam[o]-1;}
u64 Dsum(const G&g,const Mat&A,const vector<vector<int>>&d,const vector<int>&h,int v,int*nt=0){u64 S=0;int c=0;for(int o=0;o<g.n;o++)if(g.lam[o]&&d[v][o]<INF&&g.lam[o]-d[v][o]==h[v]){c++;auto l=g.lam;l[o]--;u64 t=mul(cpath(g,A,d,v,o),detM(g,A,l,v));if((rowidx(g.lam,o)+v)&1)t=sub(0,t);S=add(S,t);}if(nt)*nt=c;return S;}
Mat rmat(const G&g){Mat A(g.n,vector<u64>(g.n,0));for(int v=0;v<g.n;v++)for(int w=0;w<g.n;w++)if(v==w||g.e[v][w])A[w][v]=rnd();return A;}
G rg(int n){G g;g.n=n;g.e.assign(n,vector<char>(n,0));g.lam.assign(n,0);int m=1+ri(ri(2)?min(n,3):n);vector<int>p(n);iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),rng);for(int i=0;i<m;i++)g.lam[p[i]]=1;for(int i=m;i<n;i++)g.lam[p[ri(m)]]++;
 double q;int s=ri(4);q=s==0?1.2/n:s==1?2.0/n:s==2?0.4:0.05+0.9*(ri(1000)/1000.);
 for(int v=0;v<n;v++)for(int w=0;w<n;w++)if(v!=w&&ri(1000000)<q*1e6)g.e[v][w]=1;
 if(ri(3)==0){for(int v=0;v<n;v++)for(int w=0;w<n;w++)if(g.lam[v]&&ri(3))g.e[v][w]=0;}
 return g;}
// min-cost flow linking. node (v,t) split; horizon T=max lam. returns paths (vertex list) per start; empty if none.
struct MCF{struct E{int to;int c;long long w;};vector<E>es;vector<vector<int>>a;MCF(int n):a(n){}void ae(int u,int v,long long w){a[u].push_back(es.size());es.push_back({v,1,w});a[v].push_back(es.size());es.push_back({u,0,-w});}
 int run(int s,int t,bool cost){int f=0,n=a.size();for(;;){vector<int>pe(n,-1);if(!cost){vector<char>vis(n,0);vector<int>q{s};vis[s]=1;for(size_t i=0;i<q.size()&&!vis[t];i++)for(int x:a[q[i]])if(es[x].c&&!vis[es[x].to]){vis[es[x].to]=1;pe[es[x].to]=x;q.push_back(es[x].to);}if(!vis[t])return f;}
  else{vector<long long>D(n,LLONG_MAX/4);vector<char>in(n,0);deque<int>q{s};D[s]=0;while(q.size()){int u=q.front();q.pop_front();in[u]=0;for(int x:a[u])if(es[x].c&&D[es[x].to]>D[u]+es[x].w){D[es[x].to]=D[u]+es[x].w;pe[es[x].to]=x;if(!in[es[x].to]){in[es[x].to]=1;q.push_back(es[x].to);}}}if(pe[t]<0)return f;}
  for(int u=t;u!=s;){int x=pe[u];es[x].c--;es[x^1].c++;u=es[x^1].to;}f++;}}};
bool linking(const G&g,const vector<int>&lam,int skip,vector<vector<int>>*paths=0,bool mincost=false){int n=g.n,T=0,N=0;for(int x:lam)T=max(T,x);for(int x:lam)N+=x;auto in=[&](int v,int t){return 2*(t*n+v);};int S=2*T*n,Z=S+1;MCF F(Z+1);
 for(int t=0;t<T;t++)for(int v=0;v<n;v++)if(v!=skip){F.ae(in(v,t),in(v,t)+1,mincost?ri(50):0);if(t==0)F.ae(S,in(v,0),0);if(t<lam[v]){F.ae(in(v,t)+1,Z,0);continue;}if(t+1<T)for(int w=0;w<n;w++)if(w!=skip&&(w==v||g.e[v][w]))F.ae(in(v,t)+1,in(w,t+1),mincost?(w==v?0:1000000)+ri(50):0);}
 if(F.run(S,Z,mincost)!=N)return false;
 if(paths){paths->assign(n,{});for(int v=0;v<n;v++)if(v!=skip){int x=v,t=0;for(;;){(*paths)[v].push_back(x);int nx=-1;bool end=false;for(int i:F.a[in(x,t)+1])if(!(i&1)&&F.es[i].c==0){if(F.es[i].to==Z)end=true;else nx=(F.es[i].to/2)%n;}if(end)break;assert(nx>=0);x=nx;t++;}}}
 return true;}
string show(const G&g){string s="n="+to_string(g.n)+" lam=";for(int x:g.lam)s+=to_string(x)+",";s+=" E:";for(int v=0;v<g.n;v++)for(int w=0;w<g.n;w++)if(v!=w&&g.e[v][w])s+=" "+to_string(v)+">"+to_string(w);return s;}
