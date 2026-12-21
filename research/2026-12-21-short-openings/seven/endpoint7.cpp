// Exact two-list search for an excessively high seventh block endpoint.
// Run with ./endpoint7 H K T (T in thousandths). Emits potentially spurious
// modular hits including all actual high endpoint cases under the hypotheses.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>
#include <algorithm>
#include <functional>
#include <omp.h>
using namespace std;
using U=uint64_t; using D=__uint128_t;
// Arithmetic mod 2^192
struct W {
 D lo; U hi;
 W operator+(const W &b)const { D s=lo+b.lo;return {s,hi+b.hi+(s<lo)}; }
 W operator-()const{return {D(0)-lo,~hi+U(lo==0)};}
 W sh(int i)const{ assert(i>0&&i<64); return {lo<<i,(hi<<i)|U(lo>>(128-i))};}
 W div3()const{
   for(U carry=0;carry<3;carry++){
     D z=(D(carry)<<64)|hi; U h=z/3;
     z=((z%3)<<64)|U(lo>>64); U k=z/3;
     z=((z%3)<<64)|U(lo);
     if(z%3==0){W r{(D(k)<<64)|U(z/3),h};assert((r+r+r).lo==lo&&(r+r+r).hi==hi);return r;}
   }
   abort();
 }
 W mask(int i)const{
   assert(i>0&&i<192);if(i<128)return {lo&((D(1)<<i)-1),0};
   return {lo,hi&((U(1)<<(i-128))-1)};
 }
 U key(int m)const{
   assert(32<=m&&m<=192);
   if(m<=128)return uint32_t(lo>>(m-32));
   if(m>=160)return uint32_t(hi>>(m-160));
   return uint32_t((lo>>(m-32))|(D(hi)<<(160-m)));
 }
};
struct Node { uint32_t key, packed; int32_t next;};
int main(int argc,char **argv){
 assert(argc==4);
 const int H=atoi(argv[1]),K=atoi(argv[2]),T=atoi(argv[3]); // T in .001
 int E=(H*1000 + 585*K -7000 -T)/1000;
 assert(E>=0&&E<=16&&K<210&&H>0&&H<192);
 vector<array<int,6>> patterns;
 array<int,6> pat;
 function<void(int,int)> build=[&](int j,int budget){
   if(j==6){patterns.push_back(pat);return;}
   for(int x=0;x<=budget;x++){pat[j]=1+x;build(j+1,budget-x);}
 };
 build(0,E);
 fprintf(stderr,"input H=%d K=%d T=%d E=%d descent patterns=%zu\n",H,K,T,E,patterns.size());
 W power[210]; power[0]={1,0};
 for(int a=1;a<=K;a++)power[a]=power[a-1].sh(1).div3();
 W lim{1,0};for(int l=0;l<H;l++)lim=lim.sh(1);
 long long total=0,matches=0,exacts=0;
 const int bins=(K>=150?1<<21:K>60?1<<19:1<<12);
 #pragma omp parallel reduction(+:total,matches,exacts)
 {
   vector<int> head(bins);
   vector<Node> nodes; nodes.reserve(K*K*K/6+10);
   #pragma omp for schedule(dynamic,3)
   for(int pid=0;pid<(int)patterns.size();pid++){
     auto b=patterns[pid];
     W w[6][210];
     int B=0;
     for(int i=0;i<6;i++){
       for(int a=1;a<K;a++){
         W v=power[a].sh(b[i])+(-power[a]);
         if(B)v=v.sh(B);
         w[i][a]=i<3? v : -v;
       }
       B+=b[i];
     }
     int Amin=(T-H*1000+1000*(1+B)+584)/585;
     int m=Amin+B;
     // m is a valid lower bound even at exact equality.
     assert(m<192&&m>H&&Amin<=K);
     int reduce=max(0,H-m+32);
     assert(reduce<32);
     unsigned mask=(reduce==0?0xffffffffu:((1u<<(32-reduce))-1u));
     auto key=[&](const W &x){return m<32?unsigned(x.lo>>H)&mask:unsigned(x.key(m)>>reduce);};
     // left list contains positive sums, right list negatives,
     // so key(right) - key(left) is 0 or 1 modulo 2^(32-reduce).
     nodes.clear(); fill(head.begin(),head.end(),-1);
     for(int i=1;i<=K-6;i++)for(int j=i+1;j<=K-5;j++){
       W v=w[0][i]+w[1][j];
       for(int k=j+1;k<=K-4;k++){
         unsigned u=key(v+w[2][k]); int r=u&(bins-1);
         nodes.push_back({u,unsigned((i<<16)|(j<<8)|k),head[r]});
         head[r]=nodes.size()-1;
       }
     }
     total+=nodes.size();
     for(int r=4;r<=K-3;r++)for(int s=r+1;s<=K-2;s++){
       W v=w[3][r]+w[4][s];
       for(int t=s+1;t<=K-1;t++){
         W R=v+w[5][t]; unsigned p=key(R);
         for(unsigned delta:{0u,1u}){
           unsigned q=(p-delta)&mask;
           for(int idx=head[q&(bins-1)];idx!=-1;idx=nodes[idx].next){
             auto e=nodes[idx];
             if(e.key!=q)continue;
             int i=e.packed>>16, j=(e.packed>>8)&255,k=e.packed&255;
             if(k>=r)continue;
             ++matches;
             W L=w[0][i]+w[1][j]+w[2][k];
             W z=(R+(-L)).mask(m);
             if((z.lo==0&&z.hi==0)||z.hi>lim.hi||(z.hi==lim.hi&&z.lo>lim.lo))continue;
             ++exacts;
             #pragma omp critical
             printf("%016lx%016lx%016lx %d %d %d %d %d %d %d %d %d %d %d %d %d %d\n",z.hi,U(z.lo>>64),U(z.lo),i,j,k,r,s,t,b[0],b[1],b[2],b[3],b[4],b[5],Amin,m);
           }
         }
       }
     }
   }
 }
 fprintf(stderr,"entries each side %lld, matched %lld, exact candidates %lld\n",total,matches,exacts);
}

