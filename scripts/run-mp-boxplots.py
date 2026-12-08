#!/usr/bin/env python3
"""Offline Figure 2–4 parameter fits; append-only, self-contained JSONL log."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

from test27 import PRESETS

REGIMES = {'medium': .1, 'weak': .03, 'strong': .3}
FILES = ('locations-fp64.bin', 'observations-fp64.bin')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--exe', required=True, type=Path)
    p.add_argument('--inputs', required=True, type=Path)
    p.add_argument('--out', required=True, type=Path)
    p.add_argument('--presets', nargs='+', choices=PRESETS, default=list(PRESETS))
    p.add_argument('--regimes', nargs='+', choices=REGIMES, default=list(REGIMES))
    p.add_argument('--seeds', nargs='+', type=int, default=list(range(50)))
    p.add_argument('--accuracies', nargs='+', type=int, choices=(4, 6, 8), default=[4, 6, 8])
    p.add_argument('--gpus', type=int, default=2)
    p.add_argument('--cores', type=int, default=12)
    p.add_argument('--maxeval', type=int, default=2000)
    p.add_argument('--timeout', type=int, default=1800, help='seconds per likelihood')
    p.add_argument('--launcher', default='', help='one rank only, e.g. srun --ntasks=1')
    a = p.parse_args()
    if any(s < 0 or s > 49 for s in a.seeds) or min(a.gpus,a.cores,a.maxeval,a.timeout)<1:
        p.error('seeds must be 0..49 and resource limits positive')
    for values in (a.presets,a.regimes,a.seeds,a.accuracies):
        if len(values)!=len(set(values)): p.error('duplicate case selectors')
    try:
        import nlopt
    except ImportError:
        p.error('install the offline Python nlopt wheel and its NumPy dependency first')
    exe=a.exe.expanduser().resolve(); inputs=a.inputs.expanduser().resolve(); out=a.out.expanduser().resolve()
    if not exe.is_file() or not os.access(exe,os.X_OK): p.error('executable missing')
    hashes={}
    for regime in a.regimes:
        for seed in a.seeds:
            folder=inputs/regime/f'seed{seed}'
            h={}
            for name,size in zip(FILES,(40960*16,40960*8)):
                f=folder/name
                if not f.is_file() or f.stat().st_size!=size: p.error(f'invalid input: {f}')
                h[name]=digest(f)
            manifest=json.loads((folder/'input-manifest.json').read_text())
            if any(manifest['hashes'].get(k)!=v for k,v in h.items()): p.error(f'input hash mismatch: {folder}')
            hashes[f'{regime}/seed{seed}']=h
    out.mkdir(parents=True,exist_ok=True)
    # Exclusive campaign lock prevents concurrent writers/duplicate fits.
    import fcntl
    lock=(out/'campaign.lock').open('a')
    try: fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
    except BlockingIOError: p.error('this output directory is already in use')
    settings={'schema':'exageostat-mp-boxplots-v1','N':40960,'NB':2048,'HNB':512,
              'truth':{r:[1,b,.5] for r,b in REGIMES.items()},'nugget':1e-6,
              'start':[.8,.08,.8],'lower':[.01,.005,.1],'upper':[5,1,2],
              'optimizer':'NLopt LN_BOBYQA','ftol_abs':1e-9,'maxeval':a.maxeval,
              'exe_sha256':digest(exe),'runner_sha256':digest(Path(__file__)),
              'test27_sha256':digest(Path(__file__).with_name('test27.py')),
              'inputs_sha256':hashes,'selectors':{k:getattr(a,k) for k in ('presets','regimes','seeds','accuracies')},
              'gpus':a.gpus,'cores':a.cores,'launcher':a.launcher,'timeout':a.timeout}
    metadata=out/'campaign.json'
    if metadata.exists():
        if json.loads(metadata.read_text())!=settings: p.error('resume settings differ; choose another output directory')
    else: metadata.write_text(json.dumps(settings,indent=2)+'\n')
    log=(out/'campaign.jsonl').open('a',buffering=1)
    def emit(event,**data):
        log.write(json.dumps(dict(event=event,utc=time.strftime('%Y-%m-%dT%H:%M:%SZ',time.gmtime()),**data),allow_nan=False)+'\n')
        log.flush();os.fsync(log.fileno())
    emit('session',settings=settings,host=platform.platform(),python=sys.version,nlopt=nlopt.__version__,
         gpu_mask=os.environ.get('CUDA_VISIBLE_DEVICES'),library_path=os.environ.get('LD_LIBRARY_PATH'))
    for command in (['nvidia-smi'],['ldd',str(exe)]):
        try:
            r=subprocess.run(command,capture_output=True,text=True,timeout=20)
            emit('provenance',command=command,exit_code=r.returncode,output=r.stdout+r.stderr)
        except (OSError,subprocess.TimeoutExpired) as e: emit('provenance',command=command,error=str(e))
    failures=0
    for regime in a.regimes:
        for seed in a.seeds:
            for accuracy in a.accuracies:
                for preset in a.presets:
                    identity=f'{regime}-seed{seed}-a{accuracy}-{preset}'
                    case=out/identity
                    if case.exists():
                        # Never retry a partial, failed or capped attempt automatically.
                        if not (case/'result.json').exists():
                            emit('partial_preserved',case=identity);failures+=1
                        else:
                            previous=json.loads((case/'result.json').read_text())
                            emit('previous_result',case=identity,result=previous)
                            if previous['status']!='CONVERGED': failures+=1
                        continue
                    case.mkdir(); count=0; accepted_hashes=None
                    emit('fit_start',case=identity,regime=regime,seed=seed,accuracy=accuracy,configuration=preset)
                    opt=nlopt.opt(nlopt.LN_BOBYQA,3)
                    opt.set_lower_bounds(settings['lower']);opt.set_upper_bounds(settings['upper'])
                    opt.set_ftol_abs(1e-9);opt.set_maxeval(a.maxeval)
                    def objective(theta,grad):
                        nonlocal count,accepted_hashes
                        count+=1
                        ev=case/f'eval{count:04d}'
                        cmd=[sys.executable,str(Path(__file__).with_name('test27.py')),'--exe',str(exe),
                             '--out',str(ev),'--presets',preset,'--input-dir',str(inputs/regime/f'seed{seed}'),
                             '--n','40960','--nb','2048','--hnb','512','--gpus',str(a.gpus),
                             '--cores',str(a.cores),'--accuracy',str(accuracy),'--seed',str(seed),
                             '--theta',':'.join(format(float(x),'.17g') for x in theta),
                             '--timeout',str(a.timeout),'--launcher',a.launcher]
                        # test27 enforces one finite LLH, actual precision settings and input archive.
                        run=subprocess.run(cmd,capture_output=True,text=True)
                        rows=json.loads((ev/'summary.json').read_text()) if (ev/'summary.json').exists() else []
                        raw=(ev/preset/'raw.log').read_text(errors='replace') if (ev/preset/'raw.log').exists() else ''
                        row=rows[0] if len(rows)==1 else {}
                        archived=json.loads(row.get('input_sha256','{}'))
                        expected=hashes[f'{regime}/seed{seed}']
                        # Compare archived coordinates/observations with the supplied scientific dataset.
                        xy=(inputs/regime/f'seed{seed}'/'locations-fp64.bin').read_bytes()
                        expected_archive={'x.bin':hashlib.sha256(xy[:40960*8]).hexdigest(),
                                          'y.bin':hashlib.sha256(xy[40960*8:]).hexdigest(),
                                          'observations.bin':expected['observations-fp64.bin']}
                        valid=run.returncode==0 and row.get('status')=='OK' and archived==expected_archive
                        emit('evaluation',case=identity,evaluation=count,theta=[float(x) for x in theta],
                             valid=valid,command=cmd,report=row,runner_output=run.stdout+run.stderr,raw_log=raw)
                        if not valid: raise RuntimeError('likelihood/configuration/input validation failed; see evaluation log')
                        # Hashes and original paired files are retained; avoid terabytes of repeated input copies.
                        for name in ('x.bin','y.bin','observations.bin'):
                            (ev/preset/name).unlink()
                        accepted_hashes=archived
                        return row['llh']
                    opt.set_max_objective(objective)
                    try:
                        estimate=opt.optimize(settings['start'])
                        status=opt.last_optimize_result()
                        result=dict(status='CONVERGED' if status in (1,2,3,4) else 'CAPPED' if status==5 else 'FAILED',
                                    nlopt_status=status,theta=[float(x) for x in estimate],llh=float(opt.last_optimum_value()),
                                    evaluations=count,input_sha256=accepted_hashes)
                    except Exception as e:
                        result=dict(status='FAILED',error=str(e),evaluations=count,theta=None,llh=None)
                    (case/'result.json').write_text(json.dumps(result,indent=2)+'\n')
                    emit('fit_result',case=identity,regime=regime,seed=seed,accuracy=accuracy,configuration=preset,**result)
                    print(identity,result['status'],flush=True)
                    if result['status']!='CONVERGED': failures+=1
    completion=[]
    for regime in a.regimes:
        for preset in a.presets:
            for accuracy in a.accuracies:
                accepted=[]; unfinished=[]
                for seed in a.seeds:
                    f=out/f'{regime}-seed{seed}-a{accuracy}-{preset}'/'result.json'
                    r=json.loads(f.read_text()) if f.exists() else {}
                    (accepted if r.get('status')=='CONVERGED' and r.get('nlopt_status') in (1,2,3,4) else unfinished).append(seed)
                completion.append(dict(regime=regime,configuration=preset,accuracy=accuracy,
                                       required=len(a.seeds),converged=len(accepted),
                                       complete=len(accepted)==len(a.seeds),unfinished_seeds=unfinished))
    (out/'completion.json').write_text(json.dumps(completion,indent=2)+'\n')
    emit('session_end',selected_unsuccessful_or_partial_fits=failures,completion=completion)
    if failures: print('INCOMPLETE: failed, capped or partial fits remain; see completion.json.',flush=True)
    else: print('ALL_SELECTED_FITS_CONVERGED',flush=True)
    print(f'Send {out / "campaign.jsonl"} (gzip recommended).',flush=True)
    return 0 if failures==0 else 2


if __name__=='__main__':
    sys.exit(main())
