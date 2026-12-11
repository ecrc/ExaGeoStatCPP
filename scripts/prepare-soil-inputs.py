#!/usr/bin/env python3
import argparse,csv,json,hashlib,math,struct
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('split',type=Path);p.add_argument('out',type=Path);p.add_argument('--train',type=int,default=400000);p.add_argument('--test',type=int,default=100000);p.add_argument('--nb',type=int,default=960);a=p.parse_args()
if a.out.exists():p.error('output exists')
def read(name,n):
 with (a.split/name).open() as f:
  rows=[]
  for row in csv.reader(f):
   if len(rows)==n:break
   v=list(map(float,row));assert len(v)==3 and all(map(math.isfinite,v));rows.append(v)
 assert len(rows)==n
 return rows
tr=read('train-exageostat.csv',a.train);te=read('test-exageostat.csv',a.test)
a.out.mkdir(parents=True); n=((len(tr)+a.nb-1)//a.nb)*a.nb
for name,rows in [('train.csv',tr),('test.csv',te)]:
 with (a.out/name).open('w') as f:
  for row in rows:f.write(','.join(format(v,'.17g') for v in row)+'\n')
xy=[r[0] for r in tr]+[0.]*(n-len(tr))+[r[1] for r in tr]+[0.]*(n-len(tr));z=[r[2] for r in tr]+[0.]*(n-len(tr))
for name,vals in [('locations-fp64.bin',xy),('observations-fp64.bin',z)]:
 (a.out/name).write_bytes(struct.pack('='+str(len(vals))+'d',*vals))
meta={'train':len(tr),'test':len(te),'physical_n':n,'NB':a.nb,'distance':'great-circle, Earth radius6371km','nugget':0,'padding':'identity covariance, zero observations; LL constant removed','hashes':{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in a.out.iterdir()}}
(a.out/'input-manifest.json').write_text(json.dumps(meta,indent=2)+'\n')
