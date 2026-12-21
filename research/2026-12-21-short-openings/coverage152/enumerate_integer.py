"""Independent bounded integer-ceiling enumeration; no supplied checker imports.
All a=1..68,b=1..44 cases considered, with documented necessary pruning.
"""
from pathlib import Path
import json,gzip,time,hashlib
BASE=Path(__file__).resolve().parent
N=28*10**18;Q=2**60;STOP=2**61
P2=[1<<j for j in range(114)];P3=[3**j for j in range(69)]
def up(a,b):return (a+b-1)//b
seeds={};stats={'visited':0,'score_pruned':0,'leaves':0,'transitions':0,'splits':{}}
trace=hashlib.sha256();start=time.monotonic()
cert=gzip.open(BASE/'coverage-leaves.jsonl.gz','wt')
def leaf(p,F,B,score,forward,backward):
 pf,hf,cf=F;pb,hb,cb=B
 mf=2*hf;rf=((hf-cf)*pow(pf,-1,mf))%mf
 rb=((cb-hb)*pow(hb,-1,pb))%pb if pb>1 else 0
 modulus=mf*pb
 residue=(rf+mf*((rb-rf)*pow(mf,-1,pb)%pb))%modulus if pb>1 else rf
 upper=N*(score-Q)*20//(81*Q)
 first=residue+up(N+1-residue,modulus)*modulus
 row={'p':p,'f':forward,'b':backward,'score':score,'modulus':modulus,'residue':residue,'upper':upper}
 text=json.dumps(row,separators=(',',':'))+'\n';cert.write(text);trace.update(text.encode());stats['leaves']+=1
 for n in range(first,upper+1,modulus):
  if n in seeds:continue
  x=n
  for t in range(1,10001):
   x=(3*x+1)//2 if x&1 else x//2
   if x<n:break
  else:raise AssertionError(('no drop',n))
  seeds[n]=t

def walk(p,forward,backward,F,B,score_fixed):
 stats['visited']+=1
 pf,hf,cf=F;pb,hb,cb=B
 left=5-len(forward)-len(backward)
 current=min(Q,up(Q*hf,pf))
 score=score_fixed+current+left*Q
 if 20*score<=101*Q:
  stats['score_pruned']+=1;return
 if left==0 or 2*hf*pb>=STOP:
  leaf(p,F,B,score,forward,backward);return
 if len(forward)<p:
  for a in range(1,69):
   pa=P3[a];ta=P2[a];nf=pa*pf;nc=pa*cf+(pa-ta)*hf
   fixed=score_fixed+up(Q*(pa-ta)*hf,pa*pf)
   for b in range(1,45):
    stats['transitions']+=1
    nh=hf*P2[a+b]
    if nf<=nh:continue
    walk(p,forward+[(a,b)],backward,(nf,nh,nc),B,fixed)
 else:
  for a in range(1,69):
   pa=P3[a];ta=P2[a]
   for b in range(1,45):
    stats['transitions']+=1
    nh=hb*P2[a+b];np=pb*pa
    if np>=nh:continue
    fixed=score_fixed+up(Q*(pa-ta)*pb,nh)
    nb=(np,nh,pb*(pa-ta)+cb*P2[a+b])
    walk(p,forward,backward+[(a,b)],F,nb,fixed)
for p in range(6):
 before=len(seeds);walk(p,[],[],(1,1,0),(1,1,0),0)
 stats['splits'][p]={'new':len(seeds)-before,'total':len(seeds)}
 print('split',p,stats['splits'][p],flush=True)
cert.close()
(BASE/'seeds.tsv').write_text(''.join(f'{n}\t{seeds[n]}\n' for n in sorted(seeds)))
report={'status':'PASS','seeds':len(seeds),'max_drop':max(seeds.values()),'coverage_leaf_sha256_uncompressed':trace.hexdigest(),'stats':stats,'seconds':time.monotonic()-start}
(BASE/'integer-results.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps(report,indent=2))
