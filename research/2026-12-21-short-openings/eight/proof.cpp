#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <cassert>
#include <iomanip>
#include <limits>
#ifdef NDEBUG
#error Build with assertions enabled.
#endif
#include <vector>
#include <gmpxx.h>
#include <cstring>
using namespace std;
using u=__uint128_t; using i64=int64_t;
using cpp_int=mpz_class;
const int N=101, B=74, K=N-B, BITS=14;
static_assert(sizeof(u)==16 && !std::numeric_limits<u>::is_signed);
static_assert(N<=101 && 0<B && B<N && K>=2 && K<31 && BITS>0 && BITS<31);
static_assert(sizeof(size_t)>=8 && sizeof(unsigned long)>=8);
// Unsigned wrap modulo 2^128 is intentional. Only bits 0..N-1 matter.
const u mod=(u(1)<<N), mask=mod-1;
const int caps[15][16]={
#include "cuts.h"
};
int ft[]={74,76,76,80,80,80,80,84};
inline bool good(int j,int t,int a){ return 200*(74-t-(ft[(j+1)/2] + (j%2)))+317*a>=0; }
u inv[N+1];
int r;
using cell = i64[15][N+1][N+1]; cell lcnt, rcnt;
i64 plus_checked(i64 a,i64 b){
 assert(a>=0 && b>=0 && a<=INT64_MAX-b);
 return a+b;
}
// Count prefixes ending by time t, with j transitions and alternating sum b.
i64 left(int j,int t,int b){
 if(!j) return b==0;
 if(t<j||abs(b)>t||(j%2?b<=0:b>=0)) return 0;
 auto &v=lcnt[j][t][abs(b)]; if(v!=-1)return v;
 const int a=b+(j%2?0:t);
 return v=plus_checked(left(j,t-1,b),(good(j,t,a)?left(j-1,t-1,b+(j%2?-t:t)):0));
}
// Count suffixes from time t+1, conditional on j prior changes and sum b.
i64 right(int j,int t,int b){
 if(abs(b)>N||(j%2?b<0:b>0)) return 0;
 if(j==r) return 200*(74-N-ft[(r+1)/2])+317*(b+N*(1-r%2))>=0;
 if(t>=N-1)return 0;
 auto &v=rcnt[j][t][abs(b)]; if(v!=-1)return v;
 const int a=b+(j%2?0:t+1);
 return v=plus_checked(right(j,t+1,b),(good(j+1,t+1,a)?right(j+1,t+1,b+(j%2?-1:1)*(t+1)):0));
}
u *ptr,*finish;
void genL(int j,int t,int b,u sum){
 if (!j){assert(b==0); assert(ptr<finish); *ptr++=(sum-1)&mask;return;}
 for (;t>=j;t--){
  int a=b+(j%2?0:t), be=b+(j%2?-t:t);
  if(good(j,t,a)&&left(j-1,t-1,be)){
   assert(0<=a && a<=N && t>0 && t<N);
   u add=inv[a]<<t;
   genL(j-1,t-1,be,(j%2?sum+add:sum-add));
  }
 }
}
void genR(int j,int t,int b,u sum){
 if(j==r){assert(ptr<finish); *ptr++=(-sum)&mask;return;}
 for (++t;t<N;t++){
  int a=b+(j%2?0:t), be=b+(j%2?-t:t);
  if(good(j+1,t,a)&&right(j+1,t,be)){
   assert(0<=a&&a<=N && t>0 && t<N);
   u add=inv[a]<<t;
   genR(j+1,t,be,(j%2?sum-add:sum+add));
  }
 }
}
i64 trials=0,checked=0; cpp_int high=0,example=0;
void verify(u x){
 assert(trials<INT64_MAX); ++trials;
 cpp_int n=uint64_t(x>>64); n<<=64; n+=uint64_t(x); cpp_int y=n, low=1;
 assert(n>0);
 for(int k=0;k<8;k++){
  if(k&&y+1<(low<<ft[k]))return;
  y++; mp_bitcnt_t a=mpz_scan1(y.get_mpz_t(),0);
  assert(a>0); y>>=a; for(;a>0;--a)y*=3;
  --y; y>>=mpz_scan1(y.get_mpz_t(),0);
 }
 assert(checked<INT64_MAX); ++checked;
 if(y>high){ high=y;example=n; }
 if(y+1>=(low<<133)){cerr<<"FAIL seed "<<n<<" endpoint "<<y<<endl;abort();}
}
void radix(vector<u>& v,vector<u>& w) {
 if(v.size()<=4096){sort(v.begin(),v.end());return;}
 assert(v.size()<=UINT32_MAX);
 w.resize(v.size());
 static uint32_t d[1<<BITS];
 for (int shift=B;shift<N;shift+=BITS){
   fill(begin(d),end(d),0);
   for(u x:v)d[(x>>shift)&((1<<BITS)-1)]++;
   uint32_t total=0;
   for(auto& c:d){uint32_t t=c; c=total; total+=t;}
   assert(total==v.size());
   for(u x:v)w[d[(x>>shift)&((1<<BITS)-1)]++]=x;
   swap(w,v);
 }
}
inline int tag(u m){return m>>B;}
// If x-y modulo 2^N is less than 2^B, their tags coincide or
// the tag of y immediately precedes the tag of x, cyclically.
void join(vector<u>& a,vector<u>& b){
 vector<u>w; radix(a,w);radix(b,w);size_t lo=0;
 for(u x:a){
  int h=tag(x);
  while(lo<b.size()&&tag(b[lo])<h-1)++lo;
  for(size_t k=lo;k<b.size()&&tag(b[k])<=h;++k){
    u z=(x-b[k])&mask;
    if(z<(u(1)<<B))verify(z);
  }
  if(h==0)for(size_t k=b.size();k&&tag(b[k-1])==(1<<K)-1;--k){
    u z=(x-b[k-1])&mask;
    if(z<(u(1)<<B))verify(z);
  }
 }
}
int main(int argc,char**argv){
 inv[0]=1;for(int i=1;i<=N;i++){inv[i]=inv[i-1]*(u(-1)/3*2+1);assert(inv[i]*3==inv[i-1]);}
 const int first=argc>1?atoi(argv[1]):0,last=argc>2?atoi(argv[2]):14;
 assert(0<=first && first<=last && last<=14);
 for(r=first;r<=last;++r){
  memset(rcnt,255,sizeof rcnt);memset(lcnt,255,sizeof lcnt);
  auto c=caps[r];assert(c[0]==N-1 && c[r+1]==0);
  for(int j=0;j<=r;j++){
    assert(c[j]>=c[j+1]);
    i64 l=0,t=0;
    for(int i=0;i<=c[j];i++){
      int b=j%2?i:-i;
      i64 m=left(j,c[j],b),n=right(j,c[j+1],b);
      if(!m||!n)continue;
      l=plus_checked(l,m); t=plus_checked(t,n);
      assert(m<100000000&&n<100000000);
      vector<u>A(m),D(n);
      ptr=A.data();finish=ptr+m;genL(j,c[j],b,0);assert(ptr==A.data()+m);
      ptr=D.data();finish=ptr+n;genR(j,c[j+1],b,0);assert(ptr==D.data()+n);
      join(A,D);
    }
    if(l>0)cout<<"r "<<r<<" j "<<j<<" left "<<l<<" right "<<t<<" trials "<<trials<<" admissible "<<checked<<endl;
  }
  cout<<"MAX "<<high<<" at "<<example<<endl;
 }
}
