from pathlib import Path
from subprocess import run, check_output
p=Path('proof.cpp').read_text()
for N,B in ((23,15),(27,20)):
 f=[B]+[B-3]*7
 p1=p.replace('N=101, B=74',f'N={N}, B={B}').replace('BITS=14','BITS=4').replace('74-t','B-t').replace('74-N','B-N').replace('74,76,76,80,80,80,80,84',','.join(map(str,f))).replace('++trials;', '++trials;cerr<<uint64_t(x)<<char(10);').replace('#include "cuts.h"',',\n'.join('{'+','.join(str(N-1-(N-1)*j//(r+1)) for j in range(r+2))+'}' for r in range(15)))
 Path('toy.cpp').write_text(p1)
 run(['g++','-std=c++17','-O3','toy.cpp','-o','toy','-lgmpxx','-lgmp'],check=True)
 got=set(map(int, run(['./toy'],capture_output=True,check=True).stderr.split()))
 want=set()
 for x in range(1,2**B,2):
  y=x;prev=1; a=r=0
  for t in range(N):
   if prev!=y%2:
    r+=1
    if r>14 or 200*(B-t-f[(r+1)//2]-r%2)+317*a<0:break
   prev=y%2;a+=prev
   y=(3*y+1)//2 if prev else y//2
  else:
   if 200*(B-N-f[(r+1)//2])+317*a>=0:want.add(x)
 print('toy',N,B,'need',len(want),'got',len(got),'missing',len(want-got),flush=True)
 assert not(want-got)
