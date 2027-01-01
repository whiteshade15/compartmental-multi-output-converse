#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u; const u P=2147483647ULL;
u pw(u a,u e){u r=1;while(e){if(e&1)r=r*a%P;a=a*a%P;e>>=1;}return r;}
int rk(vector<vector<u>> M,int n){int r=0;for(int c=0;c<n;c++){int p=-1;for(int i=r;i<(int)M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[r]);u iv=pw(M[r][c],P-2);for(int i=r+1;i<(int)M.size();i++)if(M[i][c]){u f=M[i][c]*iv%P;for(int j=c;j<n;j++)M[i][j]=(M[i][j]+(P-f)*M[r][j])%P;}r++;}return r;}
int n;u rt[20][20][20],r0[20][20];bool INV=0;
bool lk(vector<vector<char>>&a,vector<int>&l){static u q[20][20][20];for(int i=0;i<n;i++)for(int j=0;j<n;j++)q[0][i][j]=i==j;
 for(int k=1;k<l[0];k++)for(int i=0;i<n;i++)for(int j=0;j<n;j++){u t=0;for(int h=0;h<n;h++)if(a[i][h])t=(t+(INV?r0[i][h]:rt[k][i][h])*q[k-1][h][j])%P;q[k][i][j]=t;}
 vector<vector<u>>N;for(int i=0;i<(int)l.size();i++)for(int k=0;k<l[i];k++)N.push_back(vector<u>(q[k][i],q[k][i]+n));return rk(N,n)==n;}
bool acyc(vector<vector<char>>a){vector<char>del(n,0);for(int r=0;r<n;r++){bool f=0;for(int v=0;v<n&&!f;v++)if(!del[v]){bool in=0;for(int w=0;w<n;w++)if(w!=v&&!del[w]&&a[v][w])in=1;if(!in){del[v]=1;f=1;}}if(!f)return 0;}return 1;}
int main(int c,char**v){n=atoi(v[1]);int seed=atoi(v[2]);double den=atof(v[3]);double T=atof(v[4]);mt19937_64 R(seed);for(auto&x:rt)for(auto&y:x)for(auto&z:y)z=R()%(P-1)+1;
 for(auto&x:r0)for(auto&y:x)y=R()%(P-1)+1;auto t0=clock();long cnt=0,cyc=0,maxout=0,hard=0;map<int,long>od;
 while(double(clock()-t0)/CLOCKS_PER_SEC<T){vector<vector<char>>a(n,vector<char>(n,0));vector<pair<int,int>>E;for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i==j)a[i][j]=1;else if(R()%10000<den*10000){a[i][j]=1;E.push_back({i,j});}
  vector<int>l;int s=n;int m=2+R()%3;for(int i=0;i<m&&s>0;i++){int k=i==m-1?s:1+R()%s;l.push_back(k);s-=k;}sort(l.rbegin(),l.rend());
  if(!lk(a,l))continue;cnt++;bool ok=0;vector<vector<char>>b;for(int tr=0;tr<2;tr++){b=a;shuffle(E.begin(),E.end(),R);for(auto e:E){b[e.first][e.second]=0;if(!lk(b,l))b[e.first][e.second]=1;}ok=acyc(b);INV=1;if(!lk(b,l)){hard++;printf("COUNTER lam");for(int x:l)printf(" %d",x);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&b[i][j])printf(" %d->%d",j+1,i+1);puts("");fflush(stdout);if(hard>5)exit(0);}INV=0;if(tr==0&&!ok)cyc++;if(tr==0){int mo=0;for(int j=0;j<n;j++){int o=0;for(int i=0;i<n;i++)if(i!=j)o+=b[i][j];mo=max(mo,o);}od[mo]++;}}
  if(0){{printf("no acyclic: lam");for(int x:l)printf(" %d",x);for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j&&b[i][j])printf(" %d->%d",j+1,i+1);puts("");}}}
 printf("n=%d linked=%ld cyclicfirst=%ld noacyc=%ld maxout:",n,cnt,cyc,hard);for(auto&x:od)printf(" %d:%ld",x.first,x.second);puts("");}
