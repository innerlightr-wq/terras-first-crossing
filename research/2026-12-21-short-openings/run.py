#!/usr/bin/env python3
"""Run checks in an isolated copy; never alter the repository or fetch inputs."""
import argparse,hashlib,json,os,pathlib,shutil,subprocess,sys,tempfile,time
from concurrent.futures import ThreadPoolExecutor
if not __debug__:raise RuntimeError('Run without -O: assertions are required.')
BASE=pathlib.Path(__file__).resolve().parent
REPO=BASE.parent.parent

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
 ap=argparse.ArgumentParser(description=__doc__);g=ap.add_mutually_exclusive_group(required=True);g.add_argument('--quick',action='store_true');g.add_argument('--full',action='store_true');args=ap.parse_args()
 for line in (BASE/'MANIFEST.sha256').read_text().splitlines():
  h,n=line.split('  ',1)
  if digest(BASE/n)!=h:raise ValueError('Manifest mismatch: '+n)
 for name,h in json.loads((BASE/'data/baseline-sha256.json').read_text()).items():
  if digest(REPO/name)!=h:raise ValueError('Historical verifier changed: '+name)
 temp=pathlib.Path(tempfile.mkdtemp(prefix='terras-review-'));root=temp/'research';shutil.copytree(BASE,root)
 shutil.copytree(REPO/'scripts',temp/'scripts');logs=temp/'logs';logs.mkdir()
 env=os.environ.copy();env.pop('PYTHONOPTIMIZE',None);env['PYTHONDONTWRITEBYTECODE']='1'
 records=[]
 def run(name,cmd,expected=None):
  before=time.monotonic()
  with (logs/(name+'.log')).open('w') as f:r=subprocess.run(cmd,cwd=root,env=env,stdout=f,stderr=subprocess.STDOUT)
  out=(logs/(name+'.log')).read_bytes()
  if r.returncode:raise RuntimeError(name+' failed; see '+str(logs/(name+'.log')))
  if expected is not None and out!=expected.read_bytes():raise ValueError(name+' expected-output mismatch')
  records.append({'stage':name,'seconds':round(time.monotonic()-before,3),'stdout_sha256':hashlib.sha256(out).hexdigest(),'status':'PASS'})
  print(name,'PASS',flush=True);return out
 py=[sys.executable,'-B']
 run('baseline-51',py+[str(temp/'scripts/verify_crossing.py')])
 run('baseline-31',py+[str(temp/'scripts/verify_81_runs.py')])
 run('conditional-arithmetic',py+['verify.py'],root/'expected.txt')
 run('staircase-independent',py+['independent/staircase_independent.py'])
 run('referee-162',py+['independent/referee162_arithmetic.py'])
 run('ordered-tail-and-controls',py+['independent/independent_eight_review.py','data/ordered-rows.json','data/universal-assumptions.json'])
 run('symbolic-101-bit-domain',py+['independent/chronological_dp.py'])
 run('higher-independent',py+['independent/independent_higher.py'])
 run('separation',py+['separation/verify.py'])
 run('primitivity',py+['independent/primitivity.py'])
 run('rational-control',py+['independent/rational_control.py'])
 run('reduction152',py+['independent/reduction152.py'])
 if args.quick:
  run('seven-independent-small',py+['independent/run_independent_seven.py','--quick'])
 else:
  def supplied():
   run('earlier-supplied',['sh','earlier/run.sh'],root/'earlier/expected.txt')
   run('eight-full',['sh','eight/run.sh'])
   run('seven-supplied',py+['seven/verify_endpoint7.py'],root/'seven/expected.txt')
   run('candidate-sets152',py+['candidate_delta/setcheck.py'],root/'candidate_delta/expected.txt')
  def coverage():
   run('generate-coverage152',py+['coverage152/enumerate_integer.py'])
   expected=json.loads((root/'certificates/coverage152-expected.json').read_text())
   actual=json.loads((root/'coverage152/integer-results.json').read_text());actual.pop('seconds',None)
   if actual!=expected:raise ValueError('152 coverage generation differs from audited certificate')
   run('verify-coverage152',py+['coverage152/verify_coverage.py'])
   seeds=[int(s.split()[0]) for s in (root/'coverage152/seeds.tsv').read_text().splitlines()]
   serial=''.join(str(n)+'\n' for n in sorted(seeds)).encode()
   wanted=json.loads((root/'certificates/seeds152.json').read_text())['exact']
   if len(seeds)!=wanted['count'] or hashlib.sha256(serial).hexdigest()!=wanted['sha256']:raise ValueError('152 Linux sorted-seed hash mismatch')
  with ThreadPoolExecutor(max_workers=3) as pool:
   tasks=[pool.submit(supplied),pool.submit(coverage),pool.submit(run,'seven-independent-full',py+['independent/run_independent_seven.py'])]
   for task in tasks:task.result()

 report={'status':'PASS','mode':'full' if args.full else 'quick','stages':records,'scope':'Local arithmetic, controls and indicated finite searches; external censuses remain imported.'}
 (logs/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
 print('ALL PASS; results:',logs,flush=True)
if __name__=='__main__':main()
