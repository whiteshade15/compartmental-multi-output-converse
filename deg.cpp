#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef unsigned __int128 u128;
// arbitrary starts/sinks. compare degree of det in one variable (loop d_v, or an edge a_e): constant weights vs time-dependent weights; also lowest degree
const u64 P=2305843009213693951ULL; u64 mul(u64 a,u64 b){return (u128)a*b%P;} u64 pw(u64 a,u64 e){u64 r=1;for(;e;e>>=1,a=mul(a,a))if(e&1)r=mul(r,a);return r;}
int n;mt19937_64 R;
u64 det(vector<vector<u64>> M){int k=M.size();u64 r=1;for(int c=0;c<k;c++){int p=-1;for(int i=c;i<k;i++)if(M[i][c]){p=i;break;}if(p<0)return 0;if(p!=c)swap(M[p],M[c]),r=(P-r)%P;r=mul(r,M[c][c]);u64 iv=pw(M[c][c],P-2);for(int i=c+1;i<k;i++)if(M[i][c]){u64 f=mul(M[i][c],iv);for(int j=c;j<k;j++)M[i][j]=(M[i][j]+P-mul(f,M[c][j]))%P;}}return r;}
int main(int c,char**v){n=atoi(v[1]);R.seed(atoi(v[2]));double den=atof(v[3]),T=atof(v[4]);int mx=atoi(v[5]);auto t0=clock();long inst=0,b[4]={0,0,0,0};
 while(double(clock()-t0)/CLOCKS_PER_SEC<T){vector<int>out(n,0);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i==j||R()%10000<den*10000)out[j]|=1<<i;int L=3+R()%5,k=2+R()%(mx-1);if(n*L<2*k)continue;
  vector<pair<int,int>>al;for(int t=0;t<L;t++)for(int x=0;x<n;x++)al.push_back({t,x});auto pick=[&]{auto a=al;shuffle(a.begin(),a.end(),R);a.resize(k);return a;};auto S=pick(),E=pick();
  auto run=[&](bool var,int ex,int ey)->pair<int,int>{// degree range in the variable on ex->ey
   vector<vector<vector<u64>>>A(L,vector<vector<u64>>(n,vector<u64>(n,0)));for(int t=0;t<L;t++)for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(out[j]>>i&1)A[t][i][j]=(t&&!var)?A[0][i][j]:R()%P;
   int N=2*L*min(k,1)+1;N=L+1;vector<u64>X,Y;for(int q=0;q<N;q++){u64 z=1+R()%(P-1);X.push_back(z);vector<vector<u64>>M(k,vector<u64>(k,0));for(int s=0;s<k;s++){vector<u64>x(n,0);x[S[s].second]=1;for(int t=S[s].first;t<L;t++){for(int f=0;f<k;f++)if(E[f].first==t)M[s][f]=x[E[f].second];if(t==L-1)break;vector<u64>y(n,0);for(int j=0;j<n;j++)if(x[j])for(int i=0;i<n;i++)if(out[j]>>i&1){u64 w=A[t][i][j];if(j==ex&&i==ey)w=mul(w,z);y[i]=(y[i]+mul(x[j],w))%P;}x=y;}}Y.push_back(det(M));}
   // interpolation (Newton -> monomial)
   vector<u64>cf(N,0),dd=Y;for(int i=1;i<N;i++)for(int j=N-1;j>=i;j--)dd[j]=mul((dd[j]+P-dd[j-1])%P,pw((X[j]+P-X[j-i])%P,P-2));for(int i=N-1;i>=0;i--){for(int j=N-1;j>0;j--)cf[j]=(cf[j-1]+P-mul(cf[j],X[i]))%P;cf[0]=(P-mul(cf[0],X[i]))%P;cf[0]=(cf[0]+dd[i])%P;}
   int lo=99,hi=-1;for(int i=0;i<N;i++)if(cf[i]){lo=min(lo,i);hi=i;}return {lo,hi};};
  int x=R()%n;auto l1=run(1,x,x);if(l1.second<0)continue;inst++;auto l0=run(0,x,x);if(l0.second!=l1.second){if(!b[0]++){printf("LOOPDEG %d const (%d,%d) var (%d,%d) S",x+1,l0.first,l0.second,l1.first,l1.second);for(auto&a:S)printf(" (%d,%d)",a.second+1,a.first);printf(" F");for(auto&a:E)printf(" (%d,%d)",a.second+1,a.first);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i!=j&&out[j]>>i&1)printf(" %d>%d",j+1,i+1);puts("");}}if(l0.first!=l1.first)b[1]++;
  vector<pair<int,int>>e;for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i!=j&&out[j]>>i&1)e.push_back({j,i});if(e.size()){auto q=e[R()%e.size()];auto a1=run(1,q.first,q.second),a0=run(0,q.first,q.second);if(a0.second!=a1.second)b[2]++;if(a0.first!=a1.first)b[3]++;}}
 printf("n=%d linked=%ld loop top mismatch=%ld loop bottom=%ld edge top=%ld edge bottom=%ld\n",n,inst,b[0],b[1],b[2],b[3]);}
