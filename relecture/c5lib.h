#include "common.h"
// starts: all (v,0) plus extra (w,s). Layered linking onto slots of lam; matrix N[(o,k),(w,s)] = e_o^T A^{k-s} e_w
bool link2(const G&g,const vector<pair<int,int>>&F,int fv=-1,int tv=0){int n=g.n,T=0;for(int x:g.lam)T=max(T,x);int N=n+F.size();auto in=[&](int v,int t){return 2*(t*n+v);};int S=2*T*n,Z=S+1;MCF M(Z+1);set<pair<int,int>>st;for(auto f:F){if(f.second>=T||f.second<=0)return false;if(!st.insert(f).second)return false;M.ae(S,in(f.first,f.second),0);}
 for(int t=0;t<T;t++)for(int v=0;v<n;v++){M.ae(in(v,t),in(v,t)+1,0);if(!t)M.ae(S,in(v,0),0);if(t<g.lam[v]){M.ae(in(v,t)+1,Z,0);continue;}if(t+1<T)for(int w=0;w<n;w++)if(w==v||(g.e[v][w]&&!(v==fv&&t<tv)))M.ae(in(v,t)+1,in(w,t+1),0);}
 return M.run(S,Z,false)==N;}
u64 detN(const G&g,const Mat&A,const vector<pair<int,int>>&F){int n=g.n;Mat M;for(int o=0;o<n;o++){vector<vector<u64>>R;vector<u64>r(n,0);r[o]=1;for(int k=0;k<g.lam[o];k++){R.push_back(r);auto q=r;for(auto f:F)q.push_back(k>=f.second?R[k-f.second][f.first]:0);M.push_back(q);vector<u64>z(n,0);for(int w=0;w<n;w++)for(int v=0;v<n;v++)z[v]=add(z[v],mul(r[w],A[w][v]));r=z;}}return det(M);}
int main_(int c,char**a){auto t0=chrono::steady_clock::now();double sec=0;int nm=0;long L,sg,sgt,sgz,nsgnz,nos,cr,crl,crz,crn,crstuck,ar,arl,arz,arn;int e1,e2,e3;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec){G g=rg(2+ri(nm-1));int n=g.n;
  if(linking(g,g.lam,-1)){L++;auto d=dists(g);auto h=hs(g,d);Mat A=rmat(g);bool any=false;int no=0;for(int v=0;v<n;v++)if(!g.lam[v]){no++;int nt;u64 S=Dsum(g,A,d,h,v,&nt);bool s=link2(g,{},v,h[v]-1);any|=s;if(s){sg++;sgt+=nt>1;if(!S){sgz++;if(e1++<3)printf("strong good but 0 v=%d %s\n",v,show(g).c_str());}}else if(S)nsgnz++;}if(no&&!any)nos++;}
  // add extra starts
  int f=1+ri(4);int m=0;for(int x:g.lam)m+=x>0;vector<int>os;for(int o=0;o<n;o++)if(g.lam[o])os.push_back(o);for(int i=0;i<f;i++)g.lam[os[ri(os.size())]]++;auto d=dists(g);auto h=hs(g,d);Mat A=rmat(g);
  {vector<int>c;for(int v=0;v<n;v++)if(h[v]>=2)c.push_back(v);shuffle(c.begin(),c.end(),rng);if((int)c.size()>=f){vector<pair<int,int>>F;for(int i=0;i<f;i++)F.push_back({c[i],h[c[i]]-1});cr++;bool l=link2(g,F);u64 D=detN(g,A,F);if(l){crl++;if(!D){crz++;if(e2++<3){printf("critical frozen: linking, det 0 %s F:",show(g).c_str());for(auto x:F)printf("(%d,%d)",x.first,x.second);puts("");}}
    bool s=false,no=false;for(int v=0;v<n;v++)if(!g.lam[v]){no=true;s|=link2(g,F,v,h[v]-1);}if(no&&!s)crstuck++;}else if(D)crn++;}}
  {int T=0;for(int x:g.lam)T=max(T,x);if(T>1){vector<pair<int,int>>F;for(int i=0;i<f;i++)F.push_back({ri(n),1+ri(T-1)});ar++;bool l=link2(g,F);u64 D=detN(g,A,F);if(l){arl++;if(!D){arz++;if(e3++<6||n<=3){printf("arbitrary starts: linking, det 0 %s F:",show(g).c_str());for(auto x:F)printf("(%d,%d)",x.first,x.second);puts("");}}}else if(D)arn++;}}
 }
 printf("linkings %ld strong-good v %ld (tied %ld) sum0: %ld; not strong-good but sum!=0: %ld; no strong-good v: %ld\ncritical frozen: %ld link %ld det0 %ld nolink&det!=0 %ld no-critical-v %ld\narbitrary starts %ld link %ld det0 %ld nolink&det!=0 %ld\n",L,sg,sgt,sgz,nsgnz,nos,cr,crl,crz,crn,crstuck,ar,arl,arz,arn);}
