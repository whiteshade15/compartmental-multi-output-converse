#include "common.h"
// refined: remove useless edges out of outputs o->w with h(w)<=lam_o+1 (det must be unchanged), then retest good v => sum!=0, and other selection rules
long lk,detdiff,good,goodzero,goodtie,nogood,sumnogood,nouniq,novS,edges;int ex=0,ex2=0;
int main(int c,char**a){rng.seed(atoi(a[1]));double sec=atof(a[2]);int nm=atoi(a[3]);auto t0=chrono::steady_clock::now();
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec){G g=rg(3+ri(nm-2));int n=g.n;if(!linking(g,g.lam,-1))continue;int no=0;for(int x:g.lam)no+=!x;if(!no)continue;lk++;
  Mat A=rmat(g);u64 D=detM(g,A,g.lam);
  for(;;){auto d=dists(g);auto h=hs(g,d);bool ch=false;for(int o=0;o<n;o++)if(g.lam[o])for(int w=0;w<n;w++)if(w!=o&&g.e[o][w]&&h[w]<=g.lam[o]+1){g.e[o][w]=0;A[w][o]=0;ch=true;edges++;}if(!ch)break;}
  if(detM(g,A,g.lam)!=D)detdiff++;
  auto d=dists(g);auto h=hs(g,d);bool any=false,uq=false,S1=false;
  for(int v=0;v<n;v++)if(!g.lam[v]){int nt;u64 S=Dsum(g,A,d,h,v,&nt);int f=0;for(int o=0;o<n;o++)if(g.lam[o]&&g.lam[o]-d[v][o]==h[v]){auto l=g.lam;l[o]--;f+=linking(g,l,v);}
   if(f){any=true;good++;goodtie+=nt>1;if(f==1)uq=true;if(!S){goodzero++;if(ex++<6)printf("GOOD v=%d ties %d good o's %d but sum 0: %s\n",v,nt,f,show(g).c_str());}}else if(S)sumnogood++;if(S)S1=true;}
  if(!any)nogood++;if(!S1)novS++;if(!uq){nouniq++;if(ex2++<4)printf("every good v has >=2 good o: %s\n",show(g).c_str());}}
 printf("linkings %ld edges removed %ld det changed %ld | good v %ld (tied %ld) with sum 0: %ld | no good v %ld | no v with sum!=0 %ld | every good v has >=2 good outputs %ld\n",lk,edges,detdiff,good,goodtie,goodzero,nogood,novS,nouniq);}
