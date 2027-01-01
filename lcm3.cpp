#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u; const u P=2147483647ULL;
u pw(u a,u e){u r=1;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;}
int rk(vector<vector<u>> M,int n){int r=0;for(int c=0;c<n;c++){int p=-1;for(int i=r;i<(int)M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[r]);u iv=pw(M[r][c],P-2);for(int i=r+1;i<(int)M.size();i++)if(M[i][c]){u f=M[i][c]*iv%P;for(int j=c;j<n;j++)M[i][j]=(M[i][j]+(P-f)*M[r][j])%P;}r++;}return r;}
int main(int c,char**v){int n=atoi(v[1]),diag=atoi(v[2]);int part=atoi(v[3]),parts=atoi(v[4]);mt19937_64 R(5);
 vector<pair<int,int>>E;for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j)E.push_back({i,j});
 // compositions: lambda sorted nonincreasing on outputs 0..m-1 (wlog by relabeling)
 vector<vector<int>>L;function<void(vector<int>,int,int)>g=[&](vector<int>a,int s,int mx){if(!s){L.push_back(a);return;}for(int k=min(s,mx);k>=1;k--){auto b=a;b.push_back(k);g(b,s-k,k);}};g({},n,n);
 vector<vector<u>> r0(n,vector<u>(n));vector<vector<vector<u>>> rt(n,r0);
 for(auto&x:r0)for(auto&y:x)y=R()%(P-1)+1;for(auto&z:rt)for(auto&x:z)for(auto&y:x)y=R()%(P-1)+1;
 long bad=0,link=0;
 long N=atol(v[5]);double den=atof(v[6]);mt19937_64 S(part+100);for(long it=0;it<N;it++){u m=0;{double de=den*(0.6+0.8*((S()%1000)/1000.0));for(size_t k=0;k<E.size();k++)if((S()%100000)/100000.0<de)m|=1ULL<<k;}int leak=diag==1?(1<<n)-1:(S()%(1<<n));vector<vector<char>>a(n,vector<char>(n,0));for(int i=0;i<n;i++)a[i][i]=1;for(size_t k=0;k<E.size();k++)if(m>>k&1)a[E[k].first][E[k].second]=1;
  // pow[k][i] = e_i A^k ; tim[k][i]= e_i A_k..A_1
  auto A0=r0;auto At=rt;for(int i=0;i<n;i++)if(!(leak>>i&1)){u s=0;for(int j=0;j<n;j++)if(j!=i&&a[j][i])s=(s+r0[j][i])%P;A0[i][i]=(P-s)%P;if(!s)a[i][i]=0;}
 static u p[8][8][8],q[8][8][8];for(int i=0;i<n;i++)for(int j=0;j<n;j++)p[0][i][j]=q[0][i][j]=i==j;
  for(int k=1;k<n;k++)for(int i=0;i<n;i++)for(int j=0;j<n;j++){u s=0,t=0;for(int l=0;l<n;l++)if(a[i][l]){s=(s+A0[i][l]*p[k-1][l][j])%P;t=(t+rt[k][i][l]*q[k-1][l][j])%P;}p[k][i][j]=s;q[k][i][j]=t;}
  for(auto&l:L){vector<vector<u>>M,N;for(int i=0;i<(int)l.size();i++)for(int k=0;k<l[i];k++){M.push_back(vector<u>(p[k][i],p[k][i]+n));N.push_back(vector<u>(q[k][i],q[k][i]+n));}
   if(rk(N,n)==n){link++;if(rk(M,n)<n){bad++;if(bad<=3){printf("BAD n=%d lam:",n);for(int x:l)printf(" %d",x);printf(" leak=%d edges(i<-j):",leak);for(size_t k=0;k<E.size();k++)if(m>>k&1)printf(" %d<-%d",E[k].first+1,E[k].second+1);puts("");}}}}}
 printf("n=%d diag=%d part=%d linked=%ld bad=%ld\n",n,diag,part,link,bad);}
