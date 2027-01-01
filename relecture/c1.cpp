#include "common.h"
// claim1: full interpolation of det M in d_v. args seed seconds nmax
int main(int c,char**a){rng.seed(atoi(a[1]));double sec=atof(a[2]);int nm=atoi(a[3]);auto t0=chrono::steady_clock::now();long gr=0,cases=0,bad=0,neg=0,zero=0,cyc=0,tie=0,nz=0,tiezero=0,lam1=0,thr=0,nonreach=0,outbad=0,outc=0;
 while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec){G g=rg(2+ri(nm-1));int n=g.n;gr++;auto d=dists(g);auto h=hs(g,d);Mat A=rmat(g);int D=0;for(int x:g.lam)D+=x*(x-1)/2;D++;
  for(int v=0;v<n;v++){bool out=g.lam[v]>0;if(h[v]==-INF){nonreach++;continue;}
   vector<u64>xs,ys;Mat B=A;for(int i=0;i<=D;i++){B[v][v]=i+1;xs.push_back(i+1);ys.push_back(detM(g,B,g.lam));}
   // Newton -> coeffs
   vector<u64>cf=ys;for(int j=1;j<=D;j++)for(int i=D;i>=j;i--)cf[i]=mul(sub(cf[i],cf[i-1]),inv(sub(xs[i],xs[i-j])));
   vector<u64>p(D+1,0);for(int i=D;i>=0;i--){for(int j=D;j>0;j--)p[j]=sub(p[j-1],mul(p[j],xs[i]));p[0]=sub(0,mul(p[0],xs[i]));p[0]=add(p[0],cf[i]);}
   if(out){outc++;int b=max(0,h[v]-g.lam[v]-1);for(int j=b+1;j<=D;j++)if(p[j]){outbad++;break;}continue;}
   int t=h[v]-1;cases++;int nt;u64 S=Dsum(g,A,d,h,v,&nt);bool ok=true;for(int j=max(0,t+1);j<=D;j++)if(p[j])ok=false;if((t>=0&&t<=D?p[t]:0)!=S)ok=false;
   if(!ok){bad++;if(bad<5)printf("BAD v=%d %s\n",v,show(g).c_str());}
   neg+=t<0;zero+=t==0;tie+=nt>1;nz+=S!=0;bool on=false;for(int w=0;w<n;w++)if(w!=v&&d[v][w]<INF&&d[w][v]<INF)on=true;cyc+=on;for(int o=0;o<n;o++)if(g.lam[o]==1&&g.lam[o]-d[v][o]==h[v]){lam1++;break;}
   if(nt>1&&S==0){for(int o=0;o<n;o++)if(g.lam[o]&&g.lam[o]-d[v][o]==h[v]){auto l=g.lam;l[o]--;if(detM(g,A,l,v)){tiezero++;break;}}}
   for(int o=0;o<n;o++)if(g.lam[o]&&g.lam[o]-d[v][o]==h[v]){bool z=0;for(int q=0;q<n;q++)if(q!=o&&g.lam[q]&&d[v][q]+d[q][o]==d[v][o])z=1;if(z){thr++;break;}}
  }}
 printf("graphs %ld cases %ld BAD %ld | t<0 %ld t=0 %ld onCycle %ld ties %ld sum!=0 %ld tie&sum=0&some term!=0 %ld lam_o=1 crit %ld throughOutputs %ld nonreach %ld | outputs deg bound tested %ld bad %ld\n",gr,cases,bad,neg,zero,cyc,tie,nz,tiezero,lam1,thr,nonreach,outc,outbad);}
