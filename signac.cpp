#include <bits/stdc++.h>
using namespace std; typedef long long ll;
// arbitrary starts and sinks in the time-layered graph, loops everywhere, constant random weights.
// enumerate all linkings of minimum cost, count them with and without sign.
int n;mt19937_64 R;
int main(int c,char**v){n=atoi(v[1]);R.seed(atoi(v[2]));double den=atof(v[3]),T=atof(v[4]);int mx=atoi(v[5]);auto t0=clock();long inst=0,multi=0,canc=0,mixed=0;
 while(double(clock()-t0)/CLOCKS_PER_SEC<T){vector<vector<pair<int,ll>>>out(n);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i==j||(i>j&&R()%10000<den*10000))out[j].push_back({i,(ll)(R()%(1ull<<50))});
  int L=3+R()%4,k=2+R()%(mx-1);if(n*L<2*k)continue;vector<pair<int,int>>al;for(int t=0;t<L;t++)for(int x=0;x<n;x++)al.push_back({t,x});auto pick=[&]{auto a=al;shuffle(a.begin(),a.end(),R);a.resize(k);sort(a.begin(),a.end());return a;};auto S=pick(),E=pick();
  // state: position of each start token (-1 not started, -2-j ended in sink j)
  map<vector<int>,array<ll,3>>cur,nx;cur[vector<int>(k,-1)]={0,1,0};bool big=0;
  for(int t=0;t<L&&!big;t++){// place starts at time t
   nx.clear();for(auto&[p,val]:cur){vector<int>q=p;bool ok=1;int occ=0;for(int x:q)if(x>=0)occ|=1<<x;for(int i=0;i<k;i++)if(S[i].first==t){if(occ>>S[i].second&1){ok=0;break;}occ|=1<<S[i].second;q[i]=S[i].second;}if(!ok)continue;
     for(int j=0;j<k;j++)if(E[j].first==t){if(!(occ>>E[j].second&1)){ok=0;break;}for(int i=0;i<k;i++)if(q[i]==E[j].second)q[i]=-2-j;}if(!ok)continue;nx[q]=val;}
   cur.swap(nx);if(t==L-1)break;nx.clear();
   for(auto&[p,val]:cur){vector<int>q=p;function<void(int,int,ll)>rec=[&](int i,int occ,ll co){if(i==k){auto it=nx.find(q);ll C=val[0]+co;if(it==nx.end())nx[q]={C,val[1],0};else if(C<it->second[0])it->second={C,val[1],0};else if(C==it->second[0])it->second[1]+=val[1];return;}if(p[i]<0){rec(i+1,occ,co);return;}for(auto&e:out[p[i]])if(!(occ>>e.first&1)){q[i]=e.first;rec(i+1,occ|1<<e.first,co+e.second);}q[i]=p[i];};rec(0,0,0);if(nx.size()>200000){big=1;break;}}
   cur.swap(nx);}
  if(big)continue;ll best=LLONG_MAX,tot=0,sg=0;for(auto&[p,val]:cur){bool ok=1;for(int x:p)if(x>-2)ok=0;if(!ok)continue;int s=1;for(int i=0;i<k;i++)for(int j=i+1;j<k;j++)if(p[i]<p[j])s=-s;if(val[0]<best)best=val[0],tot=sg=0;if(val[0]==best)tot+=val[1],sg+=s*val[1];}
  if(best==LLONG_MAX)continue;inst++;if(tot>1){multi++;if(sg==0)canc++;if(llabs(sg)!=tot){mixed++;if(mixed<=3){printf("MIXED tot=%lld signed=%lld starts",tot,sg);for(auto&x:S)printf(" (%d,%d)",x.second+1,x.first);printf(" sinks");for(auto&x:E)printf(" (%d,%d)",x.second+1,x.first);for(int j=0;j<n;j++)for(auto&e:out[j])if(e.first!=j)printf(" %d>%d",j+1,e.first+1);puts("");}}}}
 printf("n=%d k<=%d linked=%ld several optimal=%ld mixed signs=%ld total cancellation=%ld\n",n,mx,inst,multi,mixed,canc);}
