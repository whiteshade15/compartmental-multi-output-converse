#include <bits/stdc++.h>
using namespace std; typedef long long ll;
struct Ed{int to;int cap;ll c;int id;};
struct MCF{vector<Ed>e;vector<vector<int>>g;MCF(int n):g(n){}void add(int a,int b,ll c,int id){g[a].push_back(e.size());e.push_back({b,1,c,id});g[b].push_back(e.size());e.push_back({a,0,-c,-1});}
 int run(int s,int t,int F){int f=0;while(f<F){vector<ll>d(g.size(),4000000000000000000LL);vector<int>pe(g.size(),-1);vector<char>in(g.size(),0);deque<int>q{s};d[s]=0;while(q.size()){int v=q.front();q.pop_front();in[v]=0;for(int i:g[v])if(e[i].cap&&d[v]+e[i].c<d[e[i].to]){d[e[i].to]=d[v]+e[i].c;pe[e[i].to]=i;if(!in[e[i].to]){in[e[i].to]=1;q.push_back(e[i].to);}}}
  if(pe[t]<0)return f;for(int v=t;v!=s;){int i=pe[v];e[i].cap--;e[i^1].cap++;v=e[i^1].to;}f++;}return f;}};
int main(int c,char**v){int n=atoi(v[1]);mt19937_64 R(atoi(v[2]));double den=atof(v[3]),T=atof(v[4]);int mode=atoi(v[5]);auto t0=clock();long cnt=0,non=0;
 while(double(clock()-t0)/CLOCKS_PER_SEC<T){vector<pair<int,int>>E;vector<ll>W;for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i==j||R()%10000<den*10000){E.push_back({j,i});{ll w=(ll)(R()%1000000000)*10000;if(mode==1&&i!=j)w+=1000000000000000LL;if(mode==2&&i==j)w+=1000000000000000LL;if(mode==3&&i==j)w=0;if(mode==4&&i==j)w=-((ll)(R()%1000000000)*10000);W.push_back(w);}}
  vector<int>l(n,0);int s=n,m=1+R()%3;for(int i=0;i<m&&s>0;i++){int k=i==m-1?s:1+R()%s;l[i]=k;s-=k;}int L=*max_element(l.begin(),l.end());
  vector<int>ref;bool uni=1,ok=1;for(int rep=0;rep<4&&uni;rep++){MCF F(2*n*L+2);int S=2*n*L,D=S+1;auto a=[&](int t,int x){return 2*(t*n+x);};int id=0;
   for(int x=0;x<n;x++)F.add(S,a(0,x),0,-1);for(int t=0;t<L;t++){for(int x=0;x<n;x++){F.add(a(t,x),a(t,x)+1,0,-1);if(l[x]>t)F.add(a(t,x)+1,D,0,-1);}if(t+1<L)for(size_t k=0;k<E.size();k++,id++)if(l[E[k].first]<=t)F.add(a(t,E[k].first)+1,a(t+1,E[k].second),W[k]+R()%50,id);}
   if(F.run(S,D,n)<n){ok=0;break;}vector<int>u;for(size_t i=0;i<F.e.size();i+=2)if(F.e[i].id>=0&&!F.e[i].cap)u.push_back(F.e[i].id);sort(u.begin(),u.end());if(rep==0)ref=u;else if(u!=ref)uni=0;}
  if(!ok)continue;cnt++;if(!uni){non++;if(non<=1){printf("NONUNIQUE lam");for(int x:l)printf(" %d",x);for(auto&e:E)if(e.first!=e.second)printf(" %d->%d",e.first+1,e.second+1);puts("");}}}
 printf("mode=%d ",mode);printf("n=%d linked=%ld nonunique=%ld\n",n,cnt,non);}
