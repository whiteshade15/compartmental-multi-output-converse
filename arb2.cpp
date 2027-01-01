#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef unsigned __int128 u128;
// starts: V x {0} plus delayed starts D; slots (o,k),k<lam_o; compare constant weights with time-dependent weights
const u64 P=2305843009213693951ULL; u64 mul(u64 a,u64 b){return (u128)a*b%P;} u64 pw(u64 a,u64 e){u64 r=1;for(;e;e>>=1,a=mul(a,a))if(e&1)r=mul(r,a);return r;}
int n; mt19937_64 R;
int rankm(vector<vector<u64>> M){int r=0;int C=M[0].size();for(int c=0;c<C&&r<(int)M.size();c++){int p=-1;for(size_t i=r;i<M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[r]);u64 iv=pw(M[r][c],P-2);for(size_t i=r+1;i<M.size();i++)if(M[i][c]){u64 f=mul(M[i][c],iv);for(int j=c;j<C;j++)M[i][j]=(M[i][j]+P-mul(f,M[r][j]))%P;}r++;}return r;}
int main(int c,char**v){n=atoi(v[1]);R.seed(atoi(v[2]));double den=atof(v[3]),T=atof(v[4]);int maxd=atoi(v[5]);auto t0=clock();long cnt=0,bad=0;
 while(double(clock()-t0)/CLOCKS_PER_SEC<T){vector<int>out(n,0);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i!=j&&R()%10000<den*10000)out[j]|=1<<i;
  int tot=2+R()%maxd,s=tot;int L=3+R()%5;(void)s;
  vector<pair<int,int>>D;{vector<pair<int,int>>al;for(int x=0;x<n;x++)for(int t=0;t<L;t++)al.push_back({x,t});shuffle(al.begin(),al.end(),R);if((int)al.size()<tot)continue;D.assign(al.begin(),al.begin()+tot);}
  vector<vector<int>>slot(n,vector<int>(L,-1));{vector<pair<int,int>>al;int no=1+R()%n;for(int x=0;x<no;x++)for(int t=0;t<L;t++)al.push_back({x,t});shuffle(al.begin(),al.end(),R);if((int)al.size()<tot)continue;for(int i=0;i<tot;i++)slot[al[i].first][al[i].second]=i;}
  auto rk=[&](bool var){vector<vector<u64>>A(n,vector<u64>(n,0));auto fresh=[&]{for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i==j||out[j]>>i&1)A[i][j]=R()%P;};fresh();
   vector<vector<vector<u64>>>E(L+1,vector<vector<u64>>(n,vector<u64>(tot,0)));for(int t=L-1;t>=0;t--){if(var)fresh();for(int x=0;x<n;x++){if(slot[x][t]>=0){E[t][x][slot[x][t]]=1;continue;}if(t+1<L)for(int y=0;y<n;y++)if(A[y][x])for(int q=0;q<tot;q++)E[t][x][q]=(E[t][x][q]+mul(A[y][x],E[t+1][y][q]))%P;}}
   vector<vector<u64>>M;for(auto&d:D)M.push_back(E[min(d.second,L)][d.first]);return rankm(M);};
  int a=rk(1);int b=rk(0);if(a<tot)continue;cnt++;if(b<a){bad++;if(bad<=3){printf("BAD sinks");for(int o=0;o<n;o++)for(int k=0;k<L;k++)if(slot[o][k]>=0)printf(" (%d,%d)",o+1,k);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(out[j]>>i&1)printf(" %d>%d",j+1,i+1);printf(" D");for(auto&d:D)printf(" (%d,%d)",d.first+1,d.second);puts("");}}}
 printf("n=%d maxd=%d linked=%ld bad=%ld\n",n,maxd,cnt,bad);}
