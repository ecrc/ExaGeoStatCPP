#!/usr/bin/env python3
"""Prepare training-only XYZ temperature residuals, with hashed identity padding."""
import argparse,csv,hashlib,json,math,struct
from pathlib import Path
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('csv',type=Path);p.add_argument('out',type=Path);p.add_argument('--train',type=int,default=400000);p.add_argument('--nb',type=int,default=960);a=p.parse_args()
if a.out.exists():p.error('output exists')
if a.train<=0 or a.nb<=0:p.error('positive train and NB required')
rows=[]
with a.csv.open() as f:
 for row in csv.reader(f):
  if len(row)!=4:p.error('Expected headerless x_km,y_km,z_km,temperature_residual_C')
  values=list(map(float,row))
  if not all(map(math.isfinite,values)):p.error('Nonfinite input')
  rows.append(values)
if len(rows)!=a.train:p.error('Unexpected training row count')
a.out.mkdir(parents=True);n=((len(rows)+a.nb-1)//a.nb)*a.nb
with (a.out/'train.csv').open('w') as f:
 for row in rows:f.write(','.join(format(v,'.17g') for v in row)+'\n')
xy=[r[0] for r in rows]+[0.]*(n-len(rows))+[r[1] for r in rows]+[0.]*(n-len(rows))
z=[r[3] for r in rows]+[0.]*(n-len(rows));xyz=[v for r in rows for v in r[:3]]+[0.]*(3*(n-len(rows)))
for name,values in [('locations-fp64.bin',xy),('observations-fp64.bin',z),('xyz-fp64.bin',xyz)]:
 (a.out/name).write_bytes(struct.pack('<'+str(len(values))+'d',*values))
meta=dict(dimension=3,train=len(rows),test=0,physical_n=n,NB=a.nb,distance='Euclidean XYZ km',nugget=1e-6,columns=['x_km','y_km','z_km','temperature_residual_C'],padding='identity covariance, zero observations; LL constant removed',hashes={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in a.out.iterdir()})
(a.out/'input-manifest.json').write_text(json.dumps(meta,indent=2)+'\n')
