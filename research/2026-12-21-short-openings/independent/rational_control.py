from fractions import Fraction as F
import json
from pathlib import Path

def logbounds(x,m=180):
 z=(x-1)/(x+1);v=2*sum((z**(2*i+1)/F(2*i+1) for i in range(m)),F())
 return v,v+2*z**(2*m+1)/((2*m+1)*(1-z*z))
l2,u2=logbounds(F(2));l15,u15=logbounds(F(3,2));l3,u3=l2+l15,u2+u15
P,Q=630118245525664765,397560349370386783;N=28*10**18
Llo,Lhi=P*l2-Q*u3,P*u2-Q*l3
word='11011011100'*50
assert word.count('1')==350 and len(word)==550
coef=F(1);aff=F(0);phi=0;q=0
minprefix=F(10**9)
for t,b in enumerate(word):
 if b=='1':aff+=1/(3*coef);phi=3*phi+2**t;q+=1;coef*=F(3,2)
 else:coef/=2
 minprefix=min(minprefix,coef)
assert minprefix>1
assert coef*F(3,4)>1
assert coef<30
assert 130*(10**21+152)<2**80-1
S10=F(3511,2187)*sum((F(2048,2187)**i for i in range(10)),F())
# Full S>S10. e^L-1 < L/(1-L), hence endpoint seed n>2N.
assert S10>1+(2*N+1)*Lhi/(1-Lhi)
# S<152, so n<151/Lambda<10^21.
assert 151/Llo<10**21
r=(-phi*pow(3**350,-1,2**550))%(2**550)
assert r>10**21
# The rational n thus cannot be integral: first550 parity word requires n=r mod2^550.
result={'prefix_word':'(11011011100)^50','then':'10 1^(Q-351) 0^(P-Q-201)','prefix_steps':550,'prefix_odds':350,'prefix_least_integer_realizer':r,'rational_seed_interval':['2N','10^21'],'first10block_normalized_sum':str(S10),'first10block_normalized_sum_approx':float(S10),'total_rises':152,'nonintegrality_reason':'Prefix least positive representative exceeds10^21; endpoint rational seed below10^21.'}
print(json.dumps(result,indent=2));Path(__file__).with_suffix('.json').write_text(json.dumps(result,indent=2)+'\n')
