#!/usr/bin/env python3
"""Validate supplied hit certificates, NOT their completeness. Supplement path argument."""
from pathlib import Path
import sys,json,hashlib
p=Path(sys.argv[1]);out=[]
for f in sorted((p/'join/results').glob('*.summary.jsonl')):
    if f.name.startswith('d_eighth'):r=9
    elif f.name.startswith('B'):r=int(f.name[1])
    else:continue
    data=[json.loads(s) for s in f.read_text().splitlines() if s.startswith('{')]
    maxS=maxdrop=0
    for rec in data:
        n=int(rec['n']);x=n;S=0;bs=[];bits=[]
        for _ in range(r):
            a=b=0
            while x&1:x=(3*x+1)//2;a+=1
            while not x&1:x//=2;b+=1
            bs.append([a,b]);bits.append(x.bit_length());S+=a
        assert bs==rec['blocks'] and bits==rec['bits'] and S==rec['score']
        if r==9:assert x<2**130
        x=n;d=0
        while x>=2**71:
            x=(3*x+1)//2 if x&1 else x//2;d+=1
            assert d<10000
        assert d==rec['steps_below_2_71']
        maxS=max(maxS,S);maxdrop=max(maxdrop,d)
    out.append({'file':f.name,'count':len(data),'max_score':maxS,'max_steps_below_2pow71':maxdrop,'sha256':hashlib.sha256(f.read_bytes()).hexdigest()})
print(json.dumps({'certificate_contents':out,'claim':'Listed witnesses checked; completeness and pruned production searches remain imported.'},indent=2))
