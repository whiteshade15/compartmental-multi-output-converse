#include "common.h"
// claim2 + det facts. args: mode(r seed sec nmax | e n part parts)
long gr,lk,bad2,badminh,detz,detnolink,nov,tieAll,critzero,minhzero,anyminhzero,badfirst,minhbad;
int ex[10];
void test(const G&g){gr++;int n=g.n;bool L=linking(g,g.lam,-1);Mat A=rmat(g);u64 D=detM(g,A,g.lam);if(!L){if(D)detnolink++;return;}
 int no=0;for(int x:g.lam)no+=x==0;if(!no)return;lk++;if(!D){detz++;if(ex[0]++<5)printf("LINKING BUT DET=0 %s\n",show(g).c_str());}
 auto d=dists(g);auto h=hs(g,d);int mh=INF;for(int v=0;v<n;v++)if(!g.lam[v])mh=min(mh,h[v]);bool any=false,anyS=false,mAny=false,mAll=true,mS=false,uniq=false,cz=false;
 for(int v=0;v<n;v++)if(!g.lam[v]){int nt;u64 S=Dsum(g,A,d,h,v,&nt);bool f=false;for(int o=0;o<n;o++)if(g.lam[o]&&d[v][o]<INF&&g.lam[o]-d[v][o]==h[v]){auto l=g.lam;l[o]--;if(linking(g,l,v))f=true;}
  any|=f;anyS|=S!=0;if(f&&nt==1)uniq=true;if(f&&!S){cz=true;if(ex[4]++<2)printf("reduced linking exists but sum=0: v=%d %s\n",v,show(g).c_str());}if(h[v]==mh){mAny|=f;mAll&=f;mS|=S!=0;}}
 if(!any){bad2++;if(ex[1]++<5)printf("CLAIM2 FALSE %s\n",show(g).c_str());}
 if(!anyS){nov++;if(ex[2]++<5)printf("ALL SUMS ZERO (det%s0) %s\n",D?"!=":"=",show(g).c_str());}
 if(!mAny){badminh++;if(ex[3]++<2)printf("min-h fails (every min-h v) %s\n",show(g).c_str());}
 if(!mAll)minhbad++; if(!mS)minhzero++; if(!uniq)tieAll++; if(cz)critzero++;}
int main(int c,char**a){if(a[1][0]=='r'){rng.seed(atoi(a[2]));double sec=atof(a[3]);int nm=atoi(a[4]);auto t0=chrono::steady_clock::now();while(chrono::duration<double>(chrono::steady_clock::now()-t0).count()<sec)test(rg(2+ri(nm-1)));}
 else{int n=atoi(a[2]),pt=atoi(a[3]),ps=atoi(a[4]);rng.seed(7);vector<vector<int>>ls;function<void(vector<int>,int,int)>f=[&](vector<int>v,int r,int m){if(!r){v.resize(n);ls.push_back(v);return;}for(int x=min(r,m);x;x--){auto w=v;w.push_back(x);f(w,r-x,x);}};f({},n,n);
  for(long m=pt;m<(1L<<(n*(n-1)));m+=ps)for(auto&l:ls){G g;g.n=n;g.lam=l;g.e.assign(n,vector<char>(n,0));int b=0;for(int v=0;v<n;v++)for(int w=0;w<n;w++)if(v!=w)g.e[v][w]=m>>b++&1;test(g);}}
 printf("graphs %ld linking(with nonoutput) %ld CLAIM2bad %ld | link&det=0 %ld nolink&det!=0 %ld | no v with sum!=0: %ld | no unique-max good v %ld | some good v with zero sum %ld | min-h: none good %ld, some not good %ld, all sums zero %ld\n",gr,lk,bad2,detz,detnolink,nov,tieAll,critzero,badminh,minhbad,minhzero);}
