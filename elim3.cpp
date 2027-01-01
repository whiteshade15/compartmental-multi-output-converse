#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64; typedef unsigned __int128 u128;
// criterion C: repeatedly remove a non-output v whose maximum of lambda_o - dist(v,o) is reached at one output only
const u64 P=2305843009213693951ULL; u64 mul(u64 a,u64 b){return (u128)a*b%P;} u64 pw(u64 a,u64 e){u64 r=1;for(;e;e>>=1,a=mul(a,a))if(e&1)r=mul(r,a);return r;}
int n; vector<int> out; // out[v] bitmask of w: v->w
mt19937_64 R; map<vector<int>,bool> memo;
int rankm(vector<vector<u64>> M){int r=0;for(int c=0;c<n&&r<(int)M.size();c++){int p=-1;for(size_t i=r;i<M.size();i++)if(M[i][c]){p=i;break;}if(p<0)continue;swap(M[p],M[r]);u64 iv=pw(M[r][c],P-2);for(size_t i=r+1;i<M.size();i++)if(M[i][c]){u64 f=mul(M[i][c],iv);for(int j=c;j<n;j++)M[i][j]=(M[i][j]+P-mul(f,M[r][j]))%P;}r++;}return r;}
bool linked(const vector<int>&l){int L=*max_element(l.begin(),l.end());vector<vector<u64>>S;for(int t=L-1;t>=0;t--){if(S.size()){vector<vector<u64>>A(n,vector<u64>(n,0));for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i==j||out[j]>>i&1)A[i][j]=R()%P;for(auto&r:S){vector<u64>q(n,0);for(int i=0;i<n;i++)if(r[i])for(int j=0;j<n;j++)q[j]=(q[j]+mul(r[i],A[i][j]))%P;r=q;}}for(int i=0;i<n;i++)if(l[i]>t){vector<u64>e(n,0);e[i]=1;S.push_back(e);}}return rankm(S)==n;}
bool C(int S,vector<int>&l){if(!S)return 1;bool done=1;for(int v=0;v<n;v++)if(S>>v&1&&l[v]!=1)done=0;if(done)return 1;vector<int>k=l;k.push_back(S);auto it=memo.find(k);if(it!=memo.end())return it->second;bool r=0;
 for(int v=0;v<n&&!r;v++)if(S>>v&1&&!l[v]){int S2=S&~(1<<v);for(int w=0;w<n&&!r;w++)if((out[v]&S2)>>w&1){int seen=1<<w,fr=seen,d=1,best=-99,o=-1;bool tie=0;while(fr){int nx=0;for(int u=0;u<n;u++)if(fr>>u&1){nx|=out[u]&S2;if(l[u]){int x=l[u]-d;if(x>best)best=x,o=u,tie=0;else if(x==best)tie=1;}}nx&=~seen;seen|=nx;fr=nx;d++;}
  if(o>=0&&!tie&&best>=1){l[o]--;r=C(S2,l);l[o]++;}}}
 return memo[k]=r;}
int main(int c,char**v){n=atoi(v[1]);R.seed(atoi(v[2]));double den=atof(v[3]),T=atof(v[4]);auto t0=clock();long cnt=0,bad=0,had=0;map<int,long>h;
 while(double(clock()-t0)/CLOCKS_PER_SEC<T){out.assign(n,0);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(i!=j&&R()%10000<den*10000)out[j]|=1<<i;vector<int>l(n,0);int s=n,m=1+R()%4;for(int i=0;i<m&&s>0;i++){int k=i==m-1?s:1+R()%s;l[i]=k;s-=k;}
  if(!linked(l))continue;cnt++;memo.clear();if(!C((1<<n)-1,l)){had++;bool g=0;vector<int>o0=out;vector<pair<int,int>>e;for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(out[j]>>i&1)e.push_back({j,i});
 // delete 1,2,3,4 edges
 int K=e.size();for(int k=1;k<=5&&!g;k++){vector<int>ix(k);iota(ix.begin(),ix.end(),0);if(k>K)break;while(!g){out=o0;for(int i:ix)out[e[i].first]&=~(1<<e[i].second);memo.clear();if(C((1<<n)-1,l)){g=1;h[k]++;}int p=k-1;while(p>=0&&ix[p]==K-k+p)p--;if(p<0)break;ix[p]++;for(int q=p+1;q<k;q++)ix[q]=ix[q-1]+1;}}out=o0;if(g)continue;bad++;if(bad<=4){printf("FAIL lam");for(int x:l)printf(" %d",x);for(int j=0;j<n;j++)for(int i=0;i<n;i++)if(out[j]>>i&1)printf(" %d->%d",j+1,i+1);puts("");}}}
 for(auto&x:h)printf("del%d:%ld ",x.first,x.second); printf("needdel=%ld ",had);printf("n=%d linked=%ld C-fails=%ld\n",n,cnt,bad);}
