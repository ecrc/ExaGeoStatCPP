"""Campaign orchestration test with real NLopt and a fake application; no GPU claim."""
import hashlib,json,os
from pathlib import Path
import subprocess,sys,tempfile,unittest

ROOT=Path(__file__).resolve().parents[2]
FAKE='''#!PYTHON
import os,pathlib,sys
args=dict(x[2:].split('=',1) for x in sys.argv[1:])
p=args['mp_configuration'];n=int(args['N']);nb=int(args['dts']);mx=p.endswith('-mx');base=p.endswith('-base')
source=pathlib.Path(os.environ['EXAGEOSTAT_PAIRED_INPUT_DIR']); dest=pathlib.Path(os.environ['EXAGEOSTAT_LLH_INPUT_DIR'])
xy=(source/'locations-fp64.bin').read_bytes()
for name,content in [('x.bin',xy[:n*8]),('y.bin',xy[n*8:]),('observations.bin',(source/'observations-fp64.bin').read_bytes())]:
 (dest/name).write_bytes(content)
print(f'EXAGEOSTAT_PAIRED_INPUT_LOADED N={n}')
print(': hicma_parsec_cholesky here: wrapper timing')
print(f': hicma_parsec_cholesky\\tNB= {nb} N= {n} nb_dense_dp= {(n//nb)*(n//nb+1)//2} nb_dense_sp= 0 nb_dense_hp= 0 nb_dense_fp8= 0')
print(f"EXAGEOSTAT_MP_CONFIG preset={p} mode={8 if p.startswith('offline') else 10} runtime={0 if p.startswith('offline') else 1} fp8_enabled=1 mx={'mxfp8' if mx else 'none'} gemm_sp={'fp32' if base else 'bf16x9'} cache={0 if base else -1} N={n} NB={nb} gpus=2 problem=8 noise=1e-6 adaptive=1 memory=1 scaling=0 fixedacc={10**(-int(args['accuracy']))} mx_native={1 if mx else 0} gemm_sp_resolved={0 if base else 2} HNB=512")
print('0- Model Parameters (variance, range, smoothness): ('+', '.join(args['lb'].split(':'))+') ----> LogLi: -123.5')
'''

class CampaignTest(unittest.TestCase):
 def test_cap_log_and_resume(self):
  try: import nlopt
  except ImportError: self.skipTest('Python nlopt unavailable')
  with tempfile.TemporaryDirectory() as tmp:
   root=Path(tmp);inp=root/'inputs/weak/seed0';inp.mkdir(parents=True)
   h={}
   for name,size in [('locations-fp64.bin',40960*16),('observations-fp64.bin',40960*8)]:
    blob=bytes(size);(inp/name).write_bytes(blob);h[name]=hashlib.sha256(blob).hexdigest()
   (inp/'input-manifest.json').write_text(json.dumps({'hashes':h}))
   exe=root/'fake';exe.write_text(FAKE.replace('PYTHON',sys.executable));exe.chmod(0o755)
   cmd=[sys.executable,str(ROOT/'scripts/run-mp-boxplots.py'),'--exe',str(exe),'--inputs',str(root/'inputs'),'--out',str(root/'out'),'--regimes','weak','--seeds','0','--accuracies','5','6','8','--maxeval','1']
   run=subprocess.run(cmd,text=True,capture_output=True)
   self.assertEqual(run.returncode,2,run.stdout+run.stderr)
   rows=[json.loads(l) for l in (root/'out/campaign.jsonl').read_text().splitlines()]
   fits=[r for r in rows if r['event']=='fit_result'];ev=[r for r in rows if r['event']=='evaluation']
   self.assertEqual(rows[0]['settings']['NB'],2048)
   self.assertEqual(rows[0]['settings']['truth'],{'medium':[1,.1,.5],'weak':[1,.03,.5],'strong':[1,.3,.5]})
   self.assertTrue(all(r['report'].get('status')=='OK' and '--nb' in r['command'] and r['command'][r['command'].index('--nb')+1]=='2048' for r in ev))
   self.assertEqual(len(fits),18);self.assertTrue(all(r['status']=='CAPPED' for r in fits))
   self.assertEqual(len(ev),18);self.assertTrue(all(r['valid'] and 'hicma_parsec_cholesky\t' in r['raw_log'] for r in ev))
   completion=json.loads((root/'out/completion.json').read_text())
   self.assertEqual(len(completion),18)
   self.assertTrue(all(not c['complete'] and c['converged']==0 for c in completion))
   self.assertEqual({r['accuracy'] for r in fits},{5,6,8})
   run=subprocess.run(cmd,text=True,capture_output=True)
   self.assertEqual(run.returncode,2,run.stdout+run.stderr)
   rows=[json.loads(l) for l in (root/'out/campaign.jsonl').read_text().splitlines()]
   self.assertEqual(sum(r['event']=='evaluation' for r in rows),18)

class WrapperTest(unittest.TestCase):
 def test_all_eighteen_scopes(self):
  import shlex
  sys.path.insert(0,str(ROOT/'scripts'))
  from test27 import PRESETS
  files=list((ROOT/'scripts/mp-boxplots').glob('*.sh'))
  self.assertEqual(len(files),18)
  for preset in PRESETS:
   for regime in ('weak','medium','strong'):
    f=ROOT/'scripts/mp-boxplots'/f'{preset}-{regime}.sh'
    self.assertTrue(f.is_file())
    self.assertEqual(subprocess.run(['bash','-n',str(f)]).returncode,0)
    words=shlex.split(f.read_text().replace('\\\n',' '),comments=True)
    self.assertEqual(words[words.index('--presets')+1],preset)
    self.assertEqual(words[words.index('--regimes')+1],regime)
    self.assertEqual(words[words.index('--accuracies')+1:words.index('--accuracies')+4],['5','6','8'])
    self.assertNotIn('--seeds',words) # runner default is exactly 0..49

if __name__=='__main__': unittest.main()
