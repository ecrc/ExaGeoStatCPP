import hashlib,json,os,subprocess,sys,tempfile,unittest
from pathlib import Path
RUNNER=Path(__file__).resolve().parents[2]/'scripts/soil-estimation.py'
PRESETS=['offline-base','online-base','offline-tuned','online-tuned','offline-tuned-mx','online-tuned-mx']
class TestRunner(unittest.TestCase):
 def test_configuration_exports_and_cap(self):
  with tempfile.TemporaryDirectory() as td:
   root=Path(td);inputs=root/'inputs';inputs.mkdir()
   (inputs/'train.csv').write_text('1,2,3\n');(inputs/'test.csv').write_text('4,5,6\n')
   manifest=dict(NB=960,train=400000,test=100000,physical_n=400320,hashes={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in inputs.iterdir()})
   (inputs/'input-manifest.json').write_text(json.dumps(manifest))
   exe=root/'solver';exe.write_text('''#!/usr/bin/env python3
import json,os,sys
from pathlib import Path
a=dict(x[2:].split('=',1) for x in sys.argv[1:]);p=a['mp_configuration'];assert 'SOIL_PREDICT' not in os.environ
assert 'mspe' not in a and 'fisher' not in a
assert a['distance_metric']==('eg' if os.environ.get('EXPECTED_3D') else 'gcd') and a['max_mle_iterations']=='2000'
assert a['starting_theta']==os.environ.get('EXPECTED_START','0.005:100:0.5')
assert a['lb']==os.environ.get('EXPECTED_LB','0.000001:0.1:0.1')
assert a['ub']==os.environ.get('EXPECTED_UB','1:5000:2')
print('EXAGEOSTAT_MP_CONFIG preset='+p+' mode='+('8' if p.startswith('offline') else '10')+' gpus='+a['gpus']+' NB=960 N=400320 noise='+('1e-6' if os.environ.get('EXPECTED_3D') else '0')+' fixedacc=1e-06 mx='+('mxfp8' if p.endswith('-mx') else 'none')+' gemm_sp='+('fp32' if p.endswith('-base') else 'bf16x9')+' fp8_enabled=1 mx_native=1')
if os.environ.get('EXPECTED_3D'):print('GFS_DISTANCE euclidean_xyz_km dimension=3 nugget=1e-6')
print('SOIL_NLOPT_STATUS '+os.environ.get('MOCK_STATUS','4'));print('SOIL_EVAL 1 0.002 46 0.35 1121000')
Path('fitted-theta.txt').write_text(chr(10).join(['0.002','46','0.35','LLH 1121000']))
''');exe.write_text(exe.read_text().replace('#!/usr/bin/env python3','#!'+sys.executable));exe.chmod(0o755)
   for preset,temperature in [(p,t) for p in PRESETS for t in (0,1,2)]:
    manifest['dimension']=2;(inputs/'input-manifest.json').write_text(json.dumps(manifest))
    out=root/(preset+str(temperature));env=os.environ.copy();env['SOIL_PREDICT']='1'
    cmd=[sys.executable,str(RUNNER),'--exe',str(exe),'--inputs',str(inputs),'--out',str(out),'--preset',preset]
    if temperature:
     env.update(EXPECTED_START='400:1000:0.5',EXPECTED_LB='0.0001:1:0.1',EXPECTED_UB='100000:20000:2')
     if temperature==2:
      env['EXPECTED_3D']='1';manifest['dimension']=3
     else:manifest['dimension']=2
     (inputs/'input-manifest.json').write_text(json.dumps(manifest))
     cmd+=['--starting-theta','400:1000:0.5','--lb','0.0001:1:0.1','--ub','100000:20000:2']
    result=subprocess.run(cmd,env=env,capture_output=True,text=True)
    self.assertEqual(result.returncode,0,result.stdout+result.stderr)
    row=json.loads((out/'summary.json').read_text())[0]
    self.assertEqual(row['status'],'CONVERGED');self.assertEqual(row['theta'],[.002,46,.35]);self.assertEqual(row['prediction'],'not_run')
   out=root/'capped';env['MOCK_STATUS']='5'
   result=subprocess.run([*cmd[:cmd.index('--out')+1],str(out),'--preset','offline-base','--starting-theta','400:1000:0.5','--lb','0.0001:1:0.1','--ub','100000:20000:2'],env=env,capture_output=True,text=True)
   self.assertEqual(result.returncode,2);self.assertEqual(json.loads((out/'summary.json').read_text())[0]['status'],'CAPPED')
if __name__=='__main__':unittest.main()
