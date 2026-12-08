#!/usr/bin/env python3
"""Draw seven-method Figure 2–4 panels from offline campaign JSONL logs."""
import argparse,csv,gzip,json,math
from pathlib import Path
from test27 import PRESETS


def read_results(paths):
    results={}
    for path in paths:
        opener=gzip.open if path.suffix=='.gz' else open
        with opener(path,'rt') as f:
            for line in f:
                try: row=json.loads(line)
                except json.JSONDecodeError:
                    if not line.endswith('\n'): continue # interrupted final write
                    raise
                if row.get('event')=='previous_result':
                    continue # authoritative fit_result is already retained in the original log
                if row.get('event')!='fit_result': continue
                key=(row['regime'],row['seed'],row['accuracy'],row['configuration'])
                if key in results:
                    fields=('status','theta','llh','nlopt_status')
                    if any(results[key].get(k)!=row.get(k) for k in fields):
                        raise ValueError(f'conflicting results for {key}; select the intended attempt explicitly')
                results[key]=row
    return list(results.values())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--logs',nargs='*',type=Path,default=[])
    p.add_argument('--dense',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import numpy as np
    plt.rcParams.update({'font.size':8, 'axes.titlesize':9, 'axes.labelsize':9, 'xtick.labelsize':7, 'ytick.labelsize':7})
    rows=read_results(a.logs)
    dense=list(csv.DictReader(a.dense.open()))
    if not all(int(r['NB'])==4096 for r in dense): raise ValueError('Dense tile size must be 4096')
    a.out.mkdir(parents=True,exist_ok=True)
    labels=['Dense','Offline\nbase','Online\nbase','Offline\ntuned','Online\ntuned','Offline\ntuned MX','Online\ntuned MX']
    colors={5:'#d62728',6:'#228833',8:'#aa3377'}
    captions=[];counts=[]
    for number,(regime,beta) in enumerate([('weak',.03),('medium',.1),('strong',.3)],2):
        fig,axes=plt.subplots(3,1,figsize=(10,3.1),sharex=True,layout='constrained')
        for j,(ax,key,truth,ylabel) in enumerate(zip(axes,['variance','beta','nu'],[1,beta,.5],[r'$\sigma^2$',r'$\beta$',r'$\nu$'])):
            dv=[float(r[key]) for r in dense if r['regime']==regime and r['converged']=='True']
            if len(dv)>1: ax.boxplot([dv],positions=[0],widths=.36,showfliers=False,whis=(0,100),manage_ticks=False)
            elif dv: ax.hlines(dv[0],-.15,.15,color='black')
            for i,preset in enumerate(PRESETS,1):
                total=0
                for accuracy,offset in [(5,-.23),(6,0),(8,.23)]:
                    group=[r for r in rows if r['regime']==regime and r['configuration']==preset and r['accuracy']==accuracy]
                    values=[r['theta'][j] for r in group if r['status']=='CONVERGED' and r.get('nlopt_status') in (1,2,3,4)
                            and len(r['theta'])==3 and all(math.isfinite(v) for v in r['theta'])]
                    total+=len(values)
                    if j==0: counts.append(dict(regime=regime,configuration=preset,accuracy=accuracy,converged=len(values),capped=sum(r['status']=='CAPPED' for r in group),failed=sum(r['status']=='FAILED' for r in group)))
                    if len(values)>1:
                        b=ax.boxplot([values],positions=[i+offset],widths=.18,showfliers=False,whis=(0,100),manage_ticks=False,patch_artist=True)
                        b['boxes'][0].set(facecolor=colors[accuracy],alpha=.45)
                        for part in ('whiskers','caps','medians'):
                            for artist in b[part]: artist.set_color(colors[accuracy])
                    elif values: ax.hlines(values[0],i+offset-.08,i+offset+.08,color=colors[accuracy])
                if total==0: ax.text(i,.5,'Awaiting\nfits',ha='center',va='center',fontsize=6,transform=ax.get_xaxis_transform(),color='.5')
            ax.axhline(truth,color='#4477aa',ls='--',lw=1)
            ax.set_ylabel(ylabel,rotation=0,labelpad=16);ax.grid(axis='y',alpha=.18);ax.set_xlim(-.6,6.6)
            if regime=='weak':
                lo,hi=[(.9,1.1),(.028,.038),(.48,.53)][j]
                ax.set_ylim(lo,hi);ax.set_yticks([lo,(lo+hi)/2,hi])
        axes[-1].set_xticks(range(7),labels)
        axes[0].set_title(f'{regime.capitalize()} correlation',loc='left')
        from matplotlib.lines import Line2D
        axes[0].legend(handles=[Line2D([0],[0],color=c,lw=5,label=f'$10^{{-{e}}}$') for e,c in colors.items()],title='Matrix accuracy',loc='lower right',bbox_to_anchor=(1,1.02),borderaxespad=0,ncol=3,fontsize=6,title_fontsize=6)
        caption=(f'Figure {number}. Matérn parameter estimates under {regime} correlation (β={beta}), '
                 'comparing Dense (NB=4096) and six mixed-precision configurations (NB=2048) over 50 seeds. '
                 'Boxes show quartiles and medians; whiskers span converged estimates. Dashed lines mark truth; colors indicate matrix accuracy. '
                 'Failed, capped, and unfinished fits are excluded.'+(' Weak-regime axes are clipped to the displayed limits.' if regime=='weak' else ''))
        captions.append(caption)
        fig.savefig(a.out/f'figure-{number}-{regime}.png',dpi=180)
        fig.savefig(a.out/f'figure-{number}-{regime}.pdf')
        plt.close(fig)
    (a.out/'captions.txt').write_text('\n\n'.join(captions)+'\n')
    (a.out/'counts.json').write_text(json.dumps(counts,indent=2)+'\n')

if __name__=='__main__': main()
