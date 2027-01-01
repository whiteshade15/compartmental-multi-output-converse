#include "c5lib.h"
int main(int c,char**a){rng.seed(atoi(a[1]));double sec=atof(a[2]);int nm=atoi(a[3]);auto t0=chrono::steady_clock::now();long c3=0,c3l=0,c3bad=0,mm=0,mmbad=0,id=0,idbad=0,idnz=0,un=0,unbad=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec){
  {G g=rg(2+ri(nm-1));int n=g.n;vector<int>p(n);iota(p.begin(),p.end(),0);shuffle(p.begin(),p.end(),rng);int m=ri(n);g.lam.assign(n,0);g.lam[p[0]]=n-m;for(int i=1;i<=m;i++)g.lam[p[i]]=1;auto d=dists(g);vector<int>D;for(int v=0;v<n;v++)if(!g.lam[v])D.push_back(d[v][p[0]]);sort(D.begin(),D.end());bool hall=true;for(size_t i=0;i<D.size();i++)hall&=D[i]<=(int)i+1;bool l=linking(g,g.lam,-1);bool z=detM(g,rmat(g),g.lam)!=0;c3++;c3l+=l;if(l!=hall||z!=hall)c3bad++;}
  {G g=rg(2+ri(nm-1));int n=g.n;vector<vector<int>>p;if(linking(g,g.lam,-1)){int no=0;for(int x:g.lam)no+=!x;if(no){linking(g,g.lam,-1,&p,true);mm++;bool ok=false;for(int v=0;v<n;v++)if(!g.lam[v]){bool vis=false;for(int u=0;u<n;u++)if(u!=v)for(int x:p[u])vis|=x==v;ok|=!vis;}if(!ok)mmbad++;}}
   // identity: delete in-edges of non-output v
   for(int v=0;v<n;v++)if(!g.lam[v]){G q=g;for(int u=0;u<n;u++)q.e[u][v]=0;Mat A=rmat(q);u64 lhs=detM(q,A,q.lam);int T=0;for(int x:g.lam)T=max(T,x);
     G r;r.n=n-1;r.e.assign(n-1,vector<char>(n-1,0));auto up=[&](int i){return i+(i>=v);};Mat B(n-1,vector<u64>(n-1));for(int i=0;i<n-1;i++){r.lam.push_back(q.lam[up(i)]);for(int j=0;j<n-1;j++){r.e[i][j]=q.e[up(i)][up(j)];B[i][j]=A[up(i)][up(j)];}}
     u64 S=0;bool anyl=false;for(int s=0;s+1<T;s++)for(int w=0;w<n-1;w++)if(q.e[v][up(w)]){u64 t=mul(mul(pw(A[v][v],s),A[up(w)][v]),detN(r,B,{{w,s+1}}));if((n-1-v)&1)t=sub(0,t);S=add(S,t);anyl|=link2(r,{{w,s+1}});}
     id++;if(S!=lhs)idbad++;if(lhs)idnz++;if(anyl!=(lhs!=0))idbad++;break;}}
 }
 printf("single big output: %ld cases, %ld linking, mismatch(linking,det,hall) %ld\nmin-move linkings %ld without unvisited nonoutput %ld\nin-edge-deletion identity %ld nonzero %ld bad %ld\n",c3,c3l,c3bad,mm,mmbad,id,idnz,idbad);}
