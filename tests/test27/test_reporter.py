"""Reporter regression tests with a fake executable, not GPU validation."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

SCRIPT = Path(__file__).resolve().parents[2] / 'scripts/test27.py'
FAKE = '''#!/usr/bin/env python3
import os,pathlib
args=dict(x[2:].split('=',1) for x in __import__('sys').argv[1:])
p=args['mp_configuration'];n=int(args['N']);nb=int(args['dts']);mx=p.endswith('-mx');base=p.endswith('-base')
for name in ('x.bin','y.bin','observations.bin'):
 pathlib.Path(os.environ['EXAGEOSTAT_LLH_INPUT_DIR'],name).write_bytes(bytes(n*8))
mode=8 if p.startswith('offline') else 10
native=1 if mx else 0
cache=0 if base else -1
fp8=1
if os.environ.get('TEST_BAD')=='mx' and mx:native=0
if os.environ.get('TEST_BAD')=='cache' and not base:cache=0
if os.environ.get('TEST_BAD')=='fallback':fp8=0
if os.environ.get('TEST_BAD')=='mode':mode=5
print(': hicma_parsec_cholesky here: wrapper timing')
print(f': hicma_parsec_cholesky\\tNB= {nb} N= {n} nb_dense_dp= {(n//nb)*(n//nb+1)//2} nb_dense_sp= 0 nb_dense_hp= 0 nb_dense_fp8= 0')
print(f"EXAGEOSTAT_MP_CONFIG preset={p} mode={mode} runtime={0 if p.startswith('offline') else 1} fp8_enabled={fp8} mx={'mxfp8' if mx else 'none'} gemm_sp={'fp32' if base else 'bf16x9'} cache={cache} N={n} NB={nb} gpus=1 problem=8 noise=1e-6 adaptive=1 memory=1 scaling=0 fixedacc=1e-6 mx_native={native} gemm_sp_resolved={0 if base else 2} HNB=512")
print('0- Model Parameters (variance, range, smoothness): (1, 0.1, 0.5) ----> LogLi: -123.5')
'''


class TestReporter(unittest.TestCase):
    def run_case(self, bad=''):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);exe=root/'fake';exe.write_text(FAKE.replace('#!/usr/bin/env python3', '#!' + sys.executable));exe.chmod(0o755)
            env=os.environ.copy();env['TEST_BAD']=bad
            result=subprocess.run([sys.executable,str(SCRIPT),'--exe',str(exe),'--n','4096','--nb','4096','--out',str(root/'out')],env=env,text=True,capture_output=True)
            return result,json.loads((root/'out/summary.json').read_text())

    def test_all_six_native_pass_with_wrapper_line(self):
        result,rows=self.run_case()
        self.assertEqual(result.returncode,0,result.stderr+result.stdout)
        self.assertEqual(len(rows),6)
        self.assertTrue(all(row['status']=='OK' and row['llh']==-123.5 for row in rows))
        self.assertIn('ALL_SIX_CONFIGURATIONS_PASSED',result.stdout)

    def test_mx_cannot_silently_fall_back(self):
        result,rows=self.run_case('mx')
        self.assertEqual(result.returncode,2)
        self.assertTrue(all(row['status']=='FAILED' and row['llh'] is None for row in rows[-2:]))

    def test_tuned_cache_must_be_auto(self):
        result,rows=self.run_case('cache')
        self.assertEqual(result.returncode,2)
        self.assertTrue(all(row['status']=='FAILED' for row in rows[2:]))

    def test_native_fp8_required(self):
        result,rows=self.run_case('fallback')
        self.assertEqual(result.returncode,2)
        self.assertTrue(all(row['status']=='UNSUPPORTED' and row['llh'] is None for row in rows))

    def test_wrong_cholesky_mode_rejected(self):
        result,rows=self.run_case('mode')
        self.assertEqual(result.returncode,2)
        self.assertTrue(all(row['status']=='FAILED' for row in rows))


if __name__=='__main__':
    unittest.main()
