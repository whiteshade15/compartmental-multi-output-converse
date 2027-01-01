#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef unsigned __int128 u128;
const u64 P=2305843009213693951ULL; u64 mul(u64 a,u64 b){return (u128)a*b%P;} u64 pw(u64 a,u64 e){u64 r=1;for(;e;e>>=1,a=mul(a,a))if(e&1)r=mul(r,a);return r;}
int n; mt19937_64 R;
int rankm(vector<vector<u64>> M){int r=0;for(int c=0;c<n&&r<(int)M.size();c++){int p=-1;for(size_t i=r;i<M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[r]);u64 iv=pw(M[r][c],P-2);for(size_t i=r+1;i<M.size();i++)if(M[i][c]){u64 f=mul(M[i][c],iv);for(int j=c;j<n;j++)M[i][j]=(M[i][j]+P-mul(f,M[r][j]))%P;}r++;}return r;}
// linked on remaining set S
bool linked(int Sx,const vector<int>&out,const vector<int>&l){int L=*max_element(l.begin(),l.end());vector<vector<u64>>S;for(int t=L-1;t>=0;t--){if(S.size()){vector<vector<u64>>A(n,vector<u64>(n,0));for(int j=0;j<n;j++)for(int i=0;i<n;i++)if((Sx>>i&1)&&(Sx>>j&1)&&(i==j||out[j]>>i&1))A[i][j]=R()%P;for(auto&r:S){vector<u64>q(n,0);for(int i=0;i<n;i++)if(r[i])for(int j=0;j<n;j++)q[j]=(q[j]+mul(r[i],A[i][j]))%P;r=q;}}for(int i=0;i<n;i++)if(l[i]>t){vector<u64>e(n,0);e[i]=1;S.push_back(e);}}return rankm(S)==__builtin_popcount(Sx);}

// start removed at time 0 for vertex u (but u stays usable), slot (o,last) removed through l
bool linkedNoStart(int u,const vector<int>&out,const vector<int>&l,const vector<int>&term){int F=(1<<n)-1;int L=*max_element(l.begin(),l.end());vector<vector<u64>>S;for(int t=L-1;t>=0;t--){if(S.size()){vector<vector<u64>>A(n,vector<u64>(n,0));for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i==j||out[j]>>i&1)A[i][j]=R()%P;for(auto&r:S){vector<u64>q(n,0);for(int i=0;i<n;i++)if(r[i])for(int j=0;j<n;j++)q[j]=(q[j]+mul(r[i],A[i][j]))%P;r=q;}}for(int i=0;i<n;i++)if(l[i]>t){vector<u64>e(n,0);e[i]=1;S.push_back(e);}}for(auto&r:S)r[u]=0;return rankm(S)==n-1;}
int main(int c,char**v){n=atoi(v[1]);R.seed(atoi(v[2]));double den=atof(v[3]),T=atof(v[4]);auto t0=clock();long cnt=0;int F=(1<<n)-1;map<string,long>h;map<string,string>ex;
 while(double(clock()-t0)/CLOCKS_PER_SEC<T){vector<int>out(n,0);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i!=j&&R()%10000<den*10000)out[j]|=1<<i;vector<int>l(n,0);int s=n,m=1+R()%4;for(int i=0;i<m&&s>0;i++){int k=i==m-1?s:1+R()%s;l[i]=k;s-=k;}
  bool no=0;for(int i=0;i<n;i++)if(!l[i])no=1; if(!no||!linked(F,out,l))continue;
  vector<pair<int,int>>e;for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(out[j]>>i&1)e.push_back({j,i});shuffle(e.begin(),e.end(),R);for(auto&x:e){out[x.first]^=1<<x.second;if(!linked(F,out,l))out[x.first]^=1<<x.second;}
  cnt++;
  vector<vector<int>>D(n,vector<int>(n,99));for(int a=0;a<n;a++){D[a][a]=0;for(int b=0;b<n;b++)if(out[a]>>b&1)D[a][b]=1;}for(int k=0;k<n;k++)for(int a=0;a<n;a++)for(int b=0;b<n;b++)D[a][b]=min(D[a][b],D[a][k]+D[k][b]);
  vector<int>H(n,-99);for(int a=0;a<n;a++)for(int o=0;o<n;o++)if(l[o])H[a]=max(H[a],l[o]-D[a][o]);
  auto good=[&](int a,int o){if(l[a]||l[o]-D[a][o]!=H[a])return false;auto k=l;k[o]--;return linked(F&~(1<<a),out,k);};
  string flags;bool everyo=1;bool fixo=1,fixoall=1,glob=0,globall=1,maxd=0,src=1,srcall=1,anylarge=0;int gm=99;vector<pair<int,int>>gp;int Lm=0;for(int x:l)Lm=max(Lm,x);
  for(int o=0;o<n;o++)if(l[o]>=2){auto k=l;k[o]--;vector<int>C;for(int u=0;u<n;u++)if(!l[u]&&linkedNoStart(u,out,k,l))C.push_back(u);bool any=0;int m=99;for(int u:C)m=min(m,l[o]-D[u][o]);bool a1=0,a2=1;for(int u:C){bool g=good(u,o);any|=g;if(l[o]-D[u][o]==m){a1|=g;a2&=g;}int in=0;for(int j=0;j<n;j++)in|=out[j]>>u&1;if(!in){if(!g)srcall=0;}}
   if(!any)everyo=0;if(!a1)fixo=0;if(!a2)fixoall=0;if(any&&l[o]==Lm)anylarge=1;for(int u:C){int q=l[o]-D[u][o];if(q<gm)gm=q,gp.clear();if(q==gm)gp.push_back({u,o});}}
  for(auto&x:gp){bool g=good(x.first,x.second);glob|=g;globall&=g;}
auto put=[&](string q){if(!h[q]++){string s="lam";for(int x:l)s+=" "+to_string(x);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(out[j]>>i&1)s+=" "+to_string(j+1)+">"+to_string(i+1);ex[q]=s;}};
if(!everyo)put("A some o has no good u");if(!fixo)put("B1 some o: no farthest u good");if(!fixoall)put("B2 some o: a farthest u bad");if(!glob)put("C1 global min none good");if(!globall)put("C2 global min some bad");if(!srcall)put("D source in C_o bad");if(!anylarge)put("E largest lambda no good");}
 printf("n=%d minimal=%ld\n",n,cnt);for(auto&x:h)printf("  %s: %ld  ex %s\n",x.first.c_str(),x.second,ex[x.first].c_str());}
