from fractions import Fraction as F
from pathlib import Path
import json

def log_bounds(x,m=180):
 z=(x-1)/(x+1)
 lo=2*sum((z**(2*i+1)/F(2*i+1) for i in range(m)),F(0))
 return lo,lo+2*z**(2*m+1)/((2*m+1)*(1-z*z))
l2,u2=log_bounds(F(2));l15,u15=log_bounds(F(3,2));l3,u3=l2+l15,u2+u15
N=28*10**18
A,B=206745572560704147,130441933147714940
C,D=423372672964960618,267118416222671843
P,Q=A+C,B+D
assert A*D-C*B==1
eta=(A*l2-B*u3,A*u2-B*l3)
xi=(D*l3-C*u2,D*u3-C*l2)
Lam=(P*l2-Q*u3,P*u2-Q*l3)
assert N*eta[0]>F('50.211590')
assert N*xi[0]>F('45.96436')
assert N*Lam[1]<F('4.247226')
# E< Lambda+1/n< Lambda+1/N. Denote contraction z bound.
z=eta[0]-Lam[1]-F(1,N)
assert z>0 and N*z/(1+z)>44
# Strict expansion x_v-x_u>x_u(-lambda)>N xi>45.
assert N*xi[0]>45
assert Q//152+bool(Q%152)==2615528614278861
counts={};prims={};minprim=F(1); identity_count=0
for n in range(3,4615):
 xs=[n];qs=[0];co=[F(1)]
 for j in range(1,93):
  x=xs[-1];bit=x%2
  xs.append((3*x+1)//2 if bit else x//2);qs.append(qs[-1]+bit);co.append(co[-1]*F(3 if bit else 1,2))
  if co[-1]>=1 or xs[-1]<n:continue
  counts[j]=counts.get(j,0)+1
  primitive=all(co[v]>=co[u] or xs[v]<xs[u] for u in range(j) for v in range(u+1,j+1) if (u,v)!=(0,j))
  if primitive:
   prims[j]=prims.get(j,0)+1;minprim=min(minprim,co[-1]);assert co[-1]>F(2,3)
   order=sorted(range(j+1),key=lambda t:co[t]);assert all(xs[v]>xs[u] for u,v in zip(order,order[1:]) if (u,v)!=(j,0))
  q=qs[-1];bits=[xs[t]%2 for t in range(j)]
  vals=[j*qs[r]-r*q for r in range(j)];m=min(vals)
  for r in range(j):
   if vals[r]!=m:continue
   rotated=bits[r:]+bits[:r];pos=[t for t,b in enumerate(rotated) if b]
   mech=[i*j//q for i in range(q)];assert all(t<=s for t,s in zip(pos,mech))
   W=[3**(q-1-i)*2**s for i,s in enumerate(mech)];a=sum(W)
   L=sum(w*(1-F(2)**(t-s)) for w,t,s in zip(W,pos,mech))
   G=2**(j-r)*3**qs[r]*(xs[j]-n)
   assert a-(2**j-3**q)*xs[r]==G+L
  identity_count+=1
assert sum(counts.values())==593 and sum(prims.values())==194
assert minprim==F(243,256)
res={'P':P,'Q':Q,'N_eta_interval':[float(N*x) for x in eta],'N_xi_interval':[float(N*x) for x in xi],'N_Lambda_interval':[float(N*x) for x in Lam],'contraction_gap_lower':float(N*z/(1+z)),'max_run_lower':(Q+151)//152,'census':counts,'primitive_census':prims,'primitive_minimum':str(minprim),'weighted_identity_segments':identity_count}
print(json.dumps(res,indent=2))
Path(__file__).with_suffix('.json').write_text(json.dumps(res,indent=2)+'\n')
