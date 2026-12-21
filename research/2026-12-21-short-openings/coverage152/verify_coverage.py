"""Verify an untrusted finite coverage forest and every listed descent.
Does not import or execute either search program. It checks all finite child
choices at each internal certificate node and rebuilds all CRT progressions.
"""
if not __debug__: raise RuntimeError("Run without Python optimization; assertions are required")
from pathlib import Path
import gzip,json,hashlib,time
BASE=Path(__file__).resolve().parent
N=28*10**18;UNIT=2**60;STOP=2**61
roots=[{} for _ in range(6)];h=hashlib.sha256();leaves=0
with gzip.open(BASE/'coverage-leaves.jsonl.gz','rt') as f:
 for line in f:
  h.update(line.encode());v=json.loads(line);p=v['p']
  assert 0<=p<=5 and len(v['f'])<=p and len(v['b'])<=5-p
  assert not v['b'] or len(v['f'])==p
  node=roots[p]
  for edge in v['f']+v['b']:
   assert None not in node
   node=node.setdefault(tuple(edge),{})
  assert not node
  node[None]=(v['score'],v['modulus'],v['residue'],v['upper']);leaves+=1
report=json.loads((BASE/'integer-results.json').read_text())
assert h.hexdigest()==report['coverage_leaf_sha256_uncompressed'] and leaves==report['stats']['leaves']
ceil=lambda a,b:-(-a//b)
powers3=[3**i for i in range(69)]
covered=set();internal=0;checked_leaves=0;edges=0

def visit(node,p,depth,F,B,fixed):
 global internal,checked_leaves,edges
 pf,hf,cf=F;pb,hb,cb=B
 remaining=5-depth
 total=fixed+ceil(UNIT*hf,pf)+remaining*UNIT
 assert pf>=hf and pb<=hb and 20*total>101*UNIT
 terminal=remaining==0 or 2*hf*pb>=STOP
 if terminal:
  assert set(node)=={None}
  score,mod,residue,upper=node[None]
  assert score==total and mod==2*hf*pb
  assert 0<=residue<mod
  assert (pf*residue+cf-hf)%(2*hf)==0
  assert (hb*(residue+1)-cb)%pb==0
  assert upper==N*(total-UNIT)*20//(81*UNIT)
  first=residue+ceil(N+1-residue,mod)*mod
  for seed in range(first,upper+1,mod):covered.add(seed)
  checked_leaves+=1
  return
 assert None not in node
 internal+=1;required=0
 for a in range(1,69):
  pa=powers3[a];ta=1<<a
  if depth<p:
   pnew=pf*pa;cnew=pa*cf+(pa-ta)*hf
   nextfixed=fixed+ceil(UNIT*(pa-ta)*hf,pa*pf)
   for b in range(1,45):
    edges+=1;hnew=hf<<(a+b)
    if pnew<=hnew:continue
    bound=nextfixed+ceil(UNIT*hnew,pnew)+(remaining-1)*UNIT
    if 20*bound<=101*UNIT:continue
    required+=int((a,b) in node)
    visit(node.get((a,b),{}),p,depth+1,(pnew,hnew,cnew),B,nextfixed)
  else:
   pnew=pb*pa
   for b in range(1,45):
    edges+=1;hnew=hb<<(a+b)
    if pnew>=hnew:continue
    nextfixed=fixed+ceil(UNIT*(pa-ta)*pb,hnew)
    bound=nextfixed+ceil(UNIT*hf,pf)+(remaining-1)*UNIT
    if 20*bound<=101*UNIT:continue
    required+=int((a,b) in node)
    cnew=pb*(pa-ta)+(cb<<(a+b))
    visit(node.get((a,b),{}),p,depth+1,F,(pnew,hnew,cnew),nextfixed)
 assert len(node)==required,('extra/invalid children',p,depth)
start=time.monotonic()
for p,node in enumerate(roots):
 visit(node,p,0,(1,1,0),(1,1,0),0)
 print('coverage split',p,'PASS',len(covered),'seeds',flush=True)
listed={}
for line in (BASE/'seeds.tsv').read_text().splitlines():
 n,t=map(int,line.split());assert n not in listed;listed[n]=t
assert covered==set(listed) and len(covered)==126363
for n,t in listed.items():
 assert n>N and n%2 and 1<=t<=230
 x=n
 for step in range(1,t+1):
  x=(3*x+1)//2 if x&1 else x//2
  assert (x<n)==(step==t)
assert checked_leaves==leaves
out={'status':'PASS','roots':6,'internal_nodes':internal,'leaves':checked_leaves,'finite_child_cases_checked':edges,'covered_seeds':len(covered),'max_drop':max(listed.values()),'seconds':time.monotonic()-start}
(BASE/'coverage-verification.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
