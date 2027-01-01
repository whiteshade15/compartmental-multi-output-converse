#include "common.h"
// rotation. args seed sec nmax ; version A arbitrary critical successor (random), B adapted to L
struct R{int bad=0;string why;};
int main(int c,char**a){rng.seed(atoi(a[1]));double sec=atof(a[2]);int nm=atoi(a[3]);auto t0=chrono::steady_clock::now();long lk=0;long cyc[2]={},fail[2]={},mixed[2]={},mv[2]={},viscyc[2]={},hitwait[2]={},triv[2]={};int ex=0;map<string,long>why[2];
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec){G g;int n;
  if(lk==0){g.n=6;g.e.assign(6,vector<char>(6,0));g.lam={0,0,0,0,3,3};auto E=[&](int u,int v){g.e[u][v]=1;};E(0,1);E(0,2);E(2,4);E(1,4);E(1,5);E(3,5);}else g=rg(2+ri(nm-1));
  n=g.n;vector<vector<int>>p;if(!linking(g,g.lam,-1))continue;auto d=dists(g);auto h=hs(g,d);
  for(int rep=0;rep<4;rep++){linking(g,g.lam,-1,&p,true);lk++;
  int T=0;for(int x:g.lam)T=max(T,x);vector<vector<int>>own(T,vector<int>(n,-1));for(int v=0;v<n;v++)for(int t=0;t<(int)p[v].size();t++){assert(own[t][p[v][t]]<0);own[t][p[v][t]]=v;assert(t<=h[p[v][t]]-1);}
  for(int ver=0;ver<2;ver++){
   vector<int>cs(n,-1);for(int x=0;x<n;x++)if(h[x]!=-INF&&!(g.lam[x]&&g.lam[x]==h[x])){vector<int>o;for(int y=0;y<n;y++)if(y!=x&&g.e[x][y]&&h[y]==h[x]+1)o.push_back(y);assert(o.size());cs[x]=o[ri(o.size())];int t=h[x]-1;if(ver&&t>=0&&t<T&&own[t][x]>=0){int q=own[t][x];assert(t+1<(int)p[q].size());int y=p[q][t+1];assert(count(o.begin(),o.end(),y));cs[x]=y;}}
   vector<int>suc(n,-1),ht(n),vis(n,0);vector<vector<int>>head(n),gam(n);
   for(int u=0;u<n;u++)if(!g.lam[u]){int tu=h[u]-1,dep=0;while(p[u][dep]==u)dep++;int cc=-1;for(int t=dep;t<T;t++)if(own[t][u]>=0&&own[t][u]!=u){cc=t;break;}
    vector<int>q(tu+1,u);int x=u;while(cs[x]>=0){x=cs[x];q.push_back(x);}assert(g.lam[x]==(int)q.size());gam[u]=q;
    if(cc>=0){vis[u]=1;suc[u]=own[cc][u];ht[u]=cc;head[u]=vector<int>(cc,u);}
    else{int t=dep;while(own[t][q[t]]<0)t++;suc[u]=own[t][q[t]];ht[u]=t;head[u]=vector<int>(q.begin(),q.begin()+t);}}
   vector<int>col(n,0);for(int s=0;s<n;s++)if(!g.lam[s]&&!col[s]){int x=s;while(!col[x]){col[x]=s+1;x=suc[x];}if(col[x]!=s+1)continue;
     vector<int>C;int y=x;do{C.push_back(y);y=suc[y];}while(y!=x);cyc[ver]++;if(C.size()==1)triv[ver]++;int nv=0;for(int u:C)nv+=vis[u];if(nv&&nv<(int)C.size())mixed[ver]++;
     auto q=p;for(int u:C){q[u]=head[u];q[u].insert(q[u].end(),p[suc[u]].begin()+ht[u],p[suc[u]].end());}
     auto moves=[&](vector<vector<int>>&z){int m=0;for(auto&r:z)for(size_t i=1;i<r.size();i++)m+=r[i]!=r[i-1];return m;};
     string w;set<pair<int,int>>S;for(int u=0;u<n;u++){for(int t=0;t<(int)q[u].size();t++){if(!S.insert({q[u][t],t}).second)w="collision";bool term=t<g.lam[q[u][t]];if(term!=(t+1==(int)q[u].size()))w="terminal";if(t&&q[u][t]!=q[u][t-1]&&!g.e[q[u][t-1]][q[u][t]])w="arc";}if(q[u][0]!=u)w="start";}
     if(w.empty()){if(nv==(int)C.size()){viscyc[ver]++;if(moves(q)>=moves(p))w="moves";else w="minimality contradicted?";}
      else for(int v:C)if(!vis[v]){int z=q[v].back();if(ver&&q[v]!=gam[v])w="not gamma";for(int t=0;t<(int)q[v].size();t++)if((q[v][t]==v)!=(t<=h[v]-1)){w="wait";}if((int)q[v].size()!=g.lam[z]||g.lam[z]-d[v][z]!=h[v]||(int)q[v].size()!=h[v]+d[v][z])w="not critical end";for(int u=0;u<n;u++)if(u!=v)for(int k:q[u])if(k==v)w="v visited after";auto l=g.lam;l[z]--;if(!linking(g,l,v))w="reduced no linking";
        // verify reduced system literally
        for(int u=0;u<n;u++)if(u!=v)for(int t=0;t<(int)q[u].size();t++)if((t<l[q[u][t]])!=(t+1==(int)q[u].size()))w="reduced terminal";}}
     if(C.size()>1)for(int u:C)if(!vis[u]&&suc[u]!=u){int v=suc[u];bool in=true;for(int t=0;t<=ht[u];t++)if(p[v][t]!=v)in=false;if(in)hitwait[ver]++;}
     if(!w.empty()){fail[ver]++;why[ver][w]++;if(ver||ex++<2){printf("ver%c FAIL %s: %s\n",'A'+ver,w.c_str(),show(g).c_str());for(int u=0;u<n;u++){printf("  %d%s:",u,vis[u]?"v":"");for(int k:p[u])printf(" %d",k);printf("  | new:");for(int k:q[u])printf(" %d",k);printf(" | succ %d cs %d\n",suc[u],cs[u]);}}}
   }}}}
 for(int v=0;v<2;v++){printf("version %c: linkings %ld cycles %ld (length1 %ld, mixed %ld, all-visited %ld, hit in foreign waiting seg %ld) FAIL %ld",'A'+v,lk,cyc[v],triv[v],mixed[v],viscyc[v],hitwait[v],fail[v]);for(auto&x:why[v])printf(" [%s:%ld]",x.first.c_str(),x.second);puts("");}}
