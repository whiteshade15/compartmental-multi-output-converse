#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef unsigned __int128 u128;
const u64 P=2305843009213693951ULL; u64 mul(u64 a,u64 b){return (u128)a*b%P;} u64 pw(u64 a,u64 e){u64 r=1;for(;e;e>>=1,a=mul(a,a))if(e&1)r=mul(r,a);return r;}
int n; mt19937_64 R;
int rankm(vector<vector<u64>> M){int r=0;for(int c=0;c<n&&r<(int)M.size();c++){int p=-1;for(size_t i=r;i<M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[r]);u64 iv=pw(M[r][c],P-2);for(size_t i=r+1;i<M.size();i++)if(M[i][c]){u64 f=mul(M[i][c],iv);for(int j=c;j<n;j++)M[i][j]=(M[i][j]+P-mul(f,M[r][j]))%P;}r++;}return r;}
// linked on remaining set S
bool full(const vector<int>&out,const vector<int>&l,bool cons){int L=*max_element(l.begin(),l.end());vector<vector<u64>>S,A(n,vector<u64>(n,0));auto fr=[&]{for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i==j||out[j]>>i&1)A[i][j]=R()%P;};fr();
 for(int t=L-1;t>=0;t--){if(S.size()){if(!cons)fr();for(auto&r:S){vector<u64>q(n,0);for(int i=0;i<n;i++)if(r[i])for(int j=0;j<n;j++)if(A[i][j])q[j]=(q[j]+mul(r[i],A[i][j]))%P;r=q;}}for(int i=0;i<n;i++)if(l[i]>t){vector<u64>e(n,0);e[i]=1;S.push_back(e);}}return rankm(S)==n;}
int main(int c,char**v){n=atoi(v[1]);R.seed(atoi(v[2]));double den=atof(v[3]),T=atof(v[4]);auto t0=clock();long cnt=0,bad=0,cyc=0;
 while(double(clock()-t0)/CLOCKS_PER_SEC<T){vector<int>l(n,0);int big=1+R()%3,rel=R()%(n/2);int s=n-rel;if(s<big*2)continue;for(int i=0;i<rel;i++)l[big+i]=1;for(int i=0;i<big;i++){int k=i==big-1?s:2+R()%max(1,s-2*(big-1-i)-1);l[i]=k;s-=k;}
  vector<int>out(n,0);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i!=j&&R()%10000<den*10000)out[j]|=1<<i;
  if(!full(out,l,0))continue;vector<pair<int,int>>e;for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(out[j]>>i&1)e.push_back({j,i});shuffle(e.begin(),e.end(),R);for(auto&x:e){out[x.first]^=1<<x.second;if(!full(out,l,0))out[x.first]^=1<<x.second;}
  cnt++;if(!full(out,l,1)&&!full(out,l,1)){bad++;if(bad<4){printf("BAD lam");for(int x:l)printf(" %d",x);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(out[j]>>i&1)printf(" %d>%d",j+1,i+1);puts("");}}}
 printf("n=%d minimal linked=%ld bad=%ld\n",n,cnt,bad);}
