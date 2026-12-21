"""Verify the six-place rounded set equality against the original enumerator."""
from pathlib import Path
from hashlib import sha256
import runpy
root=Path(__file__).resolve().parent
d=runpy.run_path(str(root/'diff.py'))
r=runpy.run_path(str(root.parent/'paradox/kit/verify152.py'),run_name='__main__')
s,t=d['seeds']
assert s==r['seen'] and len(s)==126373
assert t<s and len(t)==126363
assert all(d['drop'](x)<=51 for x in s-t)
assert (d['counts'][0]['leaves'],d['counts'][1]['leaves'])==(563239,563233)
for name,st in [('rounded',s),('exact',t),('extras',s-t)]:
    serial=''.join(str(x)+'\n' for x in sorted(st)).encode('ascii')
    print(name,len(st),'sorted decimal integers with one LF each, SHA256',sha256(serial).hexdigest())
