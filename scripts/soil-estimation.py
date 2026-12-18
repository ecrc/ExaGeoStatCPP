#!/usr/bin/env python3
"""Estimate soil covariance parameters only; no prediction or uncertainty."""
import argparse,hashlib,json,math,os,re,shlex,subprocess,time,csv
from pathlib import Path
PRESETS=['offline-base','online-base','offline-tuned','online-tuned','offline-tuned-mx','online-tuned-mx']
p=argparse.ArgumentParser(description=__doc__);p.add_argument('--starting-theta',default='0.005:100:0.5');p.add_argument('--lb',default='0.000001:0.1:0.1');p.add_argument('--ub',default='1:5000:2');p.add_argument('--exe',type=Path,required=True);p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--preset',choices=PRESETS,required=True);p.add_argument('--gpus',type=int,default=2);p.add_argument('--cores',type=int,default=12);p.add_argument('--accuracy',type=int,choices=[4,6,8],default=6);p.add_argument('--maxeval',type=int,default=2000);p.add_argument('--nb',type=int,default=960);p.add_argument('--hnb',type=int,default=240);p.add_argument('--launcher',default='');p.add_argument('--p',type=int,default=1);p.add_argument('--q',type=int,default=1);p.add_argument('--validation',action='store_true');p.add_argument('--diagnostic-fp16-fallback',action='store_true');a=p.parse_args()
start=list(map(float,a.starting_theta.split(':')));lower=list(map(float,a.lb.split(':')));upper=list(map(float,a.ub.split(':')))
if not (len(start)==len(lower)==len(upper)==3 and all(math.isfinite(x) for x in start+lower+upper) and all(0<l<x<u for l,x,u in zip(lower,start,upper))):p.error('Require three finite positive bounds and strictly interior starting parameters')
a.exe=a.exe.resolve();a.inputs=a.inputs.resolve();a.out=a.out.resolve()
if not a.exe.is_file() or a.out.exists():p.error('executable missing or output already exists')
m=json.loads((a.inputs/'input-manifest.json').read_text());dimension=m.get('dimension',2);assert dimension in (2,3);
assert m['NB']==a.nb
assert m['physical_n']==((m['train']+a.nb-1)//a.nb)*a.nb
for name,h in m['hashes'].items():assert hashlib.sha256((a.inputs/name).read_bytes()).hexdigest()==h
if not a.validation:assert m['train']==400000 and m['test'] in (0,100000)
assert min(a.gpus,a.cores,a.maxeval,a.p,a.q)>0
# Never change scheduler GPU visibility. All fits run sequentially.
a.out.mkdir(parents=True)
env=os.environ.copy();env.update(SOIL_TRAIN_CSV=str(a.inputs/'train.csv'),SOIL_TEST_CSV=str(a.inputs/'test.csv'),EXAGEOSTAT_PAIRED_INPUT_DIR=str(a.inputs),OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1',PARSEC_MCA_arena_max_cached='0',MALLOC_ARENA_MAX='4',MALLOC_MMAP_THRESHOLD_='131072',MALLOC_TRIM_THRESHOLD_='131072')
env.pop('GFS_XYZ_BIN',None)
if dimension==3:env['GFS_XYZ_BIN']=str(a.inputs/'xyz-fp64.bin')
(a.out/'input-manifest.json').write_text(json.dumps(m,indent=2))
(a.out/'executable-sha256.txt').write_text(hashlib.sha256(a.exe.read_bytes()).hexdigest()+'\n')
results=[]
for preset in [a.preset]:
 case=a.out/preset;case.mkdir();runenv=env.copy()
 runenv.pop('SOIL_PREDICT',None);runenv.pop('SOIL_PREDICTION_CHECK',None)
 cmd=shlex.split(a.launcher)+[str(a.exe),'--N='+str(m['physical_n']),'--kernel=UnivariateMaternStationary','--dimension='+('3D' if dimension==3 else '2D'),'--computation=exact','--precision=double','--is_synthetic=true','--is_climate_emulator=false',f'--gpus={a.gpus}',f'--cores={a.cores}',f'--dts={a.nb}',f'--hnb={a.hnb}','--distance_metric='+('eg' if dimension==3 else 'gcd'),f'--p={a.p}',f'--q={a.q}','--banddensedp=1000','--adaptive_decision=0',f'--mp_configuration={preset}','--starting_theta='+a.starting_theta,'--initial_theta='+a.starting_theta,'--lb='+a.lb,'--ub='+a.ub,f'--max_mle_iterations={a.maxeval}','--tolerance=9',f'--accuracy={a.accuracy}','--verbose=detailed']
 (case/'command.json').write_text(json.dumps(cmd,indent=2));start=time.monotonic()
 with (case/'raw.log').open('w') as f:rc=subprocess.run(cmd,cwd=case,env=runenv,stdout=f,stderr=subprocess.STDOUT).returncode
 raw=(case/'raw.log').read_text(errors='replace');audits=re.findall(r'^EXAGEOSTAT_MP_CONFIG (.+)$',raw,re.M);status='FAILED';reason='process failed'
 try:
  assert rc==0,rc
  assert len(audits)==1,'runtime audit missing/duplicated'
  audit=dict(v.split('=',1) for v in audits[0].split());assert audit['preset']==preset
  assert int(audit['mode'])==(8 if preset.startswith('offline') else 10)
  assert int(audit['gpus'])==a.gpus and int(audit['NB'])==a.nb and int(audit['N'])==m['physical_n']
  assert float(audit['noise'])==(1e-6 if dimension==3 else 0)
  if dimension==3:assert 'GFS_DISTANCE euclidean_xyz_km dimension=3 nugget=1e-6' in raw
  assert math.isclose(float(audit['fixedacc']),10**-a.accuracy,rel_tol=1e-12)
  assert audit['mx']==('mxfp8' if preset.endswith('-mx') else 'none')
  assert audit['gemm_sp']==('fp32' if preset.endswith('-base') else 'bf16x9')
  if not a.diagnostic_fp16_fallback:assert audit['fp8_enabled']=='1','native FP8 unavailable'
  if preset.endswith('-mx'):assert audit['mx_native']=='1','native MX unavailable'
  vals=(case/'fitted-theta.txt').read_text().split();ll=float(vals[-1]);theta=list(map(float,vals[:3]));assert math.isfinite(ll) and all(math.isfinite(t) for t in theta)
  statuses=set(map(int,re.findall(r'SOIL_NLOPT_STATUS (\d+)',raw)));assert len(statuses)==1;ns=statuses.pop()
  if a.validation:
   assert a.maxeval==1 and ns==5
   ref=json.loads((a.inputs/'cpu-reference.json').read_text())['llh'];error=abs(ll-ref)
   assert error<=max(1e-6,abs(ref)*10**(-a.accuracy)*10),(ll,ref,error)
   status='VALIDATED_DIAGNOSTIC' if a.diagnostic_fp16_fallback else 'VALIDATED'
  else:
   assert ns in (1,2,3,4),'optimizer not converged'
   assert 'SOIL_PREDICTION_FINISHED' not in raw
   assert not (case/'predictions.csv').exists()
   status='CONVERGED'
  reason='';row={'configuration':preset,'status':status,'theta':theta,'llh':ll,'optimizer_status':ns,'likelihood_evaluations':len(re.findall(r'^SOIL_EVAL ',raw,re.M)),'prediction':'not_run','uncertainty':'not_run','parameter_order':['sigma2','beta_km','nu'],'dimension':dimension,'distance':('euclidean_xyz_km' if dimension==3 else 'great_circle_km'),'nugget':(1e-6 if dimension==3 else 0),'optimizer_ftol_abs':1e-9,'optimizer_xtol_rel':0.0,'optimizer_xtol_abs':0.0,'seconds':time.monotonic()-start,'runtime':audit}
 except Exception as e:reason=str(e);row={'configuration':preset,'status':('CAPPED' if 'optimizer not converged' in reason and 'ns' in locals() and ns==5 else 'FAILED'),'reason':reason,'exit_code':rc,'seconds':time.monotonic()-start}
 results.append(row);(a.out/'summary.json').write_text(json.dumps(results,indent=2)+'\n');print(preset,row['status'],reason,flush=True)
 if row['status']=='FAILED' and not a.validation:break
if len(results)!=1 or any(r['status'] not in ('CONVERGED','VALIDATED','VALIDATED_DIAGNOSTIC') for r in results):raise SystemExit(2)
print('SOIL_ESTIMATION_PASSED')
