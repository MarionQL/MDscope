#!/usr/bin/env python3
"""Plot saved MDscope footprint statistics; no trajectory reads or inference."""
import argparse
from pathlib import Path
import re
from zipfile import ZipFile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap
from matplotlib.lines import Line2D

WITH='synd4_glycolipids'; WITHOUT='synd4_no_glycolipids'
TEAL='#006971'; RUST='#aa4b26'; GOLD='#c99549'; GREY='#9eafb6'; INK='#243443'; NA='#d9dddf'
ORDER=['POPC','DPPC','DOPC','POPE','POPS','POPI','PSM','CHL1','GM1a','BGAL','CER160']
LEAVES=['upper','lower']; KINDS=['fold','area_density_ratio']
LABEL={'fold':'Composition enrichment','area_density_ratio':'Area density enrichment','contact_fraction':'Whole-lipid contact fraction','mean_min_distance_A':'Mean minimum distance (Å)','closest_distance_A':'Closest distance (Å)','fold_available_fraction':'Composition availability fraction'}
D='mean_difference_system2_minus_system1'; L='mean_difference_ci_low'; H='mean_difference_ci_high'
PAT=re.compile(r'^lipid_footprint_(.+?)_(upper|lower)_(?:(-?\d+(?:\.\d+)?)_(-?\d+(?:\.\d+)?)A_(fold_available_fraction|fold|area_density_ratio)|(contact_fraction|mean_min_distance_A|closest_distance_A))$')
CM=LinearSegmentedColormap.from_list('enrichment',[RUST,'#faf9f7',TEAL]); CM.set_bad(NA)
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,'svg.fonttype':'none','pdf.fonttype':42,'savefig.dpi':240})

def read(source,name):
    rel='statistics/time_series/'+name+'.parquet'
    if source.is_dir():
        for p in (source/rel,source/'project_summary'/rel):
            if p.is_file(): return pd.read_parquet(p)
        raise FileNotFoundError(f'Missing {rel} under {source}')
    with ZipFile(source) as z:
        hits=[n for n in z.namelist() if n==rel or n.endswith('/'+rel)]
        if len(hits)!=1: raise FileNotFoundError(f'Expected one {rel}; found {len(hits)}. Rendered PNGs are not statistics.')
        with z.open(hits[0]) as f: return pd.read_parquet(f)

def parse(t):
    t=t[t.group.isna() & t.metric.str.match(PAT,na=False)].copy()
    m=t.metric.str.extract(PAT); m.columns=['species','leaflet','lower_A','upper_A','band_kind','scalar_kind']
    t['species']=m.species; t['leaflet']=m.leaflet
    t['lower_A']=m.lower_A.astype(float); t['upper_A']=m.upper_A.astype(float)
    t['kind']=m.band_kind.fillna(m.scalar_kind)
    return t

def prepare(s,c,w,n):
    s=parse(s); s=s[s.system.isin([w,n])].copy()
    c=parse(c); c=c[((c.system_1==w)&(c.system_2==n))|((c.system_1==n)&(c.system_2==w))].copy()
    rev=c.system_1.eq(n)
    c.loc[rev,[D,L,H]]=-c.loc[rev,[D,H,L]].to_numpy(float)
    if {'mean_probability_difference_gt_0','mean_probability_difference_lt_0'} <= set(c):
        cols=['mean_probability_difference_gt_0','mean_probability_difference_lt_0']
        c.loc[rev,cols]=c.loc[rev,cols[::-1]].to_numpy()
    c[['system_1','system_2']]=[w,n]
    # Only mean-based fields are used/exported; avoid misoriented median columns.
    c=c.drop(columns=[x for x in c if x.startswith('median_')])
    for t,k,lo,hi in [(s,['system','metric'],'mean_ci_low','mean_ci_high'),(c,['metric'],L,H)]:
        if t.duplicated(k).any(): raise ValueError(f'Duplicate metric identity: {k}')
        if (t[lo]>t[hi]).any(): raise ValueError('Invalid confidence interval')
    c['ci_available']=np.isfinite(c[[L,H]]).all(axis=1)
    c['ci_excludes_zero']=c.ci_available & ((c[L]>0)|(c[H]<0))
    if s.empty or not {w,n}<=set(s.system): raise ValueError('Both conditions must contain saved footprint statistics')
    levels=set(s.ci_level.dropna())|set(c.ci_level.dropna())
    if len(levels)!=1: raise ValueError(f'Expected one saved CI level, got {levels}')
    return s,c,f'{100*float(next(iter(levels))):g}% CI'

def save(fig,out,name,preview):
    if preview: fig.text(.5,-.035,'SYNTHETIC EXAMPLE — NOT MD RESULTS',ha='center',fontsize=9,color=RUST)
    for ext in ['png','svg','pdf']: fig.savefig(out/f'{name}.{ext}',bbox_inches='tight',facecolor='white')
    plt.close(fig)

def ordered(s):
    present=set(s.loc[np.isfinite(s['mean']),'species'])
    return sorted(present,key=lambda x:(ORDER.index(x) if x in ORDER else len(ORDER),x))

def bands(s):
    return sorted(set(zip(s.lower_A.dropna(),s.loc[s.lower_A.notna(),'upper_A'])))

def bandlabel(b): return f'{b[0]:g}–{b[1]:g}'

def subset(s,kind,leaf,system=None):
    t=s[(s.kind==kind)&(s.leaflet==leaf)]
    return t if system is None else t[t.system==system]

def atlas(s,c,out,w,n,ci,preview):
    names=ordered(s); bs=bands(s)
    for kind in KINDS:
        t=s[s.kind==kind]; finite=t['mean'][np.isfinite(t['mean'])]
        if finite.empty: continue
        norm=TwoSlopeNorm(vmin=0,vcenter=1,vmax=max(2,float(finite.max())))
        fig,ax=plt.subplots(2,2,figsize=(8.4,8.2),layout='constrained',sharex=True,sharey=True)
        for i,leaf in enumerate(LEAVES):
            for j,(sys,title) in enumerate([(w,'With glycolipids'),(n,'Without glycolipids')]):
                a=ax[i,j]; q=subset(s,kind,leaf,sys).set_index(['species','lower_A','upper_A'])
                vals=np.full((len(names),len(bs)),np.nan)
                for y,sp in enumerate(names):
                    for x,(lo,hi) in enumerate(bs):
                        if (sp,lo,hi) not in q.index: continue
                        r=q.loc[(sp,lo,hi)]; v=r['mean']; vals[y,x]=v
                        if np.isfinite(v):
                            mark='*' if r.mean_ci_low>1 or r.mean_ci_high<1 else ''
                            a.text(x,y,f'{v:.2f}{mark}',ha='center',va='center',fontsize=9,color='white' if abs(norm(v)-.5)>.32 else INK)
                im=a.imshow(vals,cmap=CM,norm=norm,aspect='auto')
                a.set_title(f'{leaf.capitalize()} · {title}',fontsize=11); a.set_xticks(range(len(bs)),[bandlabel(b) for b in bs]); a.set_yticks(range(len(names)),names)
                if i==1:a.set_xlabel('Footprint distance band (Å)')
        fig.colorbar(im,ax=ax.ravel().tolist(),shrink=.76,label='Enrichment ratio (reference = 1)')
        fig.suptitle(f'{LABEL[kind]}\n* absolute {ci} excludes 1; gray = unavailable',fontweight='bold')
        save(fig,out,'spatial_atlas_'+kind,preview)

def interval(a,x,y,lo,hi,color,vertical=False):
    if not np.isfinite(y if vertical else x):return
    avail=np.isfinite([lo,hi]).all()
    if avail:
        if vertical:a.vlines(x,lo,hi,color=color,lw=1.7)
        else:a.hlines(y,lo,hi,color=color,lw=1.7)
    a.plot(x,y,'o',ms=5,color=color,mfc=color if avail else 'white',mew=1.2)

def fingerprint(s,out,w,n,ci,preview):
    bs=bands(s); fig,axes=plt.subplots(1,2,figsize=(9,4.2),layout='constrained')
    for a,kind in zip(axes,KINDS):
        a.axhline(1,color=GREY,ls='--'); a.set_title(LABEL[kind]); a.set_xticks(range(len(bs)),[bandlabel(b) for b in bs]);a.set_xlabel('Footprint distance band (Å)')
        for j,(sp,sys,col) in enumerate([('GM1a',w,TEAL),('BGAL',w,GOLD),('CER160',n,GREY)]):
            q=subset(s,kind,'upper',sys).query('species == @sp').set_index(['lower_A','upper_A']); ys=[]; xs=[]
            for i,b in enumerate(bs):
                x=i+(j-1)*.12
                if b not in q.index: ys.append(np.nan);xs.append(x);continue
                r=q.loc[b]; ys.append(r['mean']);xs.append(x);interval(a,x,r['mean'],r.mean_ci_low,r.mean_ci_high,col,True)
            a.plot(xs,ys,ls=':',color=col,alpha=.65,label=sp+(' (control)' if sys==n else ''))
        a.set_ylim(bottom=0);a.grid(axis='y',alpha=.15)
    top=max(a.get_ylim()[1] for a in axes)
    for a in axes:a.set_ylim(0,top)
    axes[0].set_ylabel('Enrichment ratio');axes[1].legend(frameon=False,fontsize=9)
    fig.suptitle(f'Upper leaflet · glycolipid spatial fingerprint\nAbsolute means and {ci}; species comparisons descriptive',fontweight='bold')
    save(fig,out,'glycolipid_spatial_fingerprint',preview)

def contrasts(s,c,out,ci,preview):
    bs=bands(s); names=ordered(s)
    for kind in KINDS:
        t=c[c.kind==kind]; valid=t[np.isfinite(t[D])];
        if valid.empty:continue
        lim=max(.1,np.nanmax(np.abs(valid[[D,L,H]].to_numpy()))) *1.12
        fig,ax=plt.subplots(2,len(bs),figsize=(3.4*len(bs),7.5),sharex=True,sharey=True,layout='constrained',squeeze=False)
        for i,leaf in enumerate(LEAVES):
            for j,b in enumerate(bs):
                a=ax[i,j];a.axvline(0,color=GREY,ls='--');a.set_title(f'{leaf.capitalize()} · {bandlabel(b)} Å');a.set_xlim(-lim,lim);a.set_ylim(len(names)-.5,-.5);a.set_yticks(range(len(names)),names);a.grid(axis='x',alpha=.15)
                q=t[(t.leaflet==leaf)&(t.lower_A==b[0])&(t.upper_A==b[1])].set_index('species')
                for y,sp in enumerate(names):
                    if sp not in q.index:continue
                    r=q.loc[sp];col=TEAL if r[H]<0 else RUST if r[L]>0 else GREY
                    interval(a,r[D],y,r[L],r[H],col)
                if i==1:a.set_xlabel('Without − with')
        fig.suptitle(f'{LABEL[kind]} · condition contrasts\n{ci}; color = pointwise CI excludes zero, not FDR significance',fontweight='bold')
        save(fig,out,'condition_contrasts_'+kind,preview)

def composition_density(s,out,w,n,preview):
    q=s[s.kind.isin(KINDS)].pivot(index=['system','leaflet','species','lower_A','upper_A'],columns='kind',values='mean').reset_index().dropna(subset=KINDS)
    if q.empty:return
    bs=bands(s);fig,ax=plt.subplots(2,2,figsize=(9,8),sharex=True,sharey=True,layout='constrained')
    lim=max(1.1,float(q[KINDS].max().max()))*1.12
    for i,leaf in enumerate(LEAVES):
        for j,(sys,col,title) in enumerate([(w,TEAL,'With'),(n,RUST,'Without')]):
            a=ax[i,j];a.axvline(1,color=GREY,ls='--');a.axhline(1,color=GREY,ls='--');a.plot([0,lim],[0,lim],color=GREY,ls=':',lw=1);a.set_xlim(0,lim);a.set_ylim(0,lim);a.set_aspect('equal');a.set_title(f'{leaf.capitalize()} · {title} glycolipids')
            for k,b in enumerate(bs):
                t=q[(q.system==sys)&(q.leaflet==leaf)&(q.lower_A==b[0])&(q.upper_A==b[1])];a.scatter(t.fold,t.area_density_ratio,marker=['o','s','^','D','v'][k%5],c=col,alpha=.72,label=bandlabel(b)+' Å')
                for r in t.itertuples():
                    if r.species in ['GM1a','BGAL','CER160'] and k==0:a.annotate(r.species,(r.fold,r.area_density_ratio),xytext=(4,4),textcoords='offset points',fontsize=8)
            if i==1:a.set_xlabel('Composition enrichment')
            if j==0:a.set_ylabel('Area density enrichment')
    ax[0,1].legend(frameon=False,fontsize=8);fig.suptitle('Relative composition versus accessible-area density\nDescriptive means; each point is a lipid × distance band',fontweight='bold')
    save(fig,out,'composition_vs_density',preview)

def proximity(s,out,w,n,ci,preview):
    names=ordered(s);fig,ax=plt.subplots(2,2,figsize=(10,7.5),sharey=True,layout='constrained')
    for i,leaf in enumerate(LEAVES):
        for j,kind in enumerate(['contact_fraction','mean_min_distance_A']):
            a=ax[i,j];a.set_title(f'{leaf.capitalize()} · {LABEL[kind]}',fontsize=10);a.set_ylim(len(names)-.5,-.5);a.set_yticks(range(len(names)),names);a.grid(axis='x',alpha=.15)
            for k,(sys,col) in enumerate([(w,TEAL),(n,RUST)]):
                q=subset(s,kind,leaf,sys).set_index('species')
                for y,sp in enumerate(names):
                    if sp in q.index:
                        r=q.loc[sp];interval(a,r['mean'],y+(k-.5)*.28,r.mean_ci_low,r.mean_ci_high,col)
            if kind=='contact_fraction':a.set_xlim(0,1)
            else:a.set_xlim(left=0)
    fig.legend(handles=[Line2D([0],[0],marker='o',color=TEAL,label='With glycolipids'),Line2D([0],[0],marker='o',color=RUST,label='Without glycolipids')],loc='outside lower center' if matplotlib.__version__.split('.')[0]=='3' and int(matplotlib.__version__.split('.')[1])>=7 else 'lower center',ncol=2,frameon=False)
    fig.suptitle(f'Protein–lipid proximity · whole-molecule heavy atoms\nAbsolute means and {ci}; open marker = CI unavailable',fontweight='bold')
    save(fig,out,'protein_lipid_proximity',preview)

def render(s,c,out,w,n,preview=False):
    s,c,ci=prepare(s,c,w,n);out.mkdir(parents=True,exist_ok=True)
    s.to_csv(out/'lipid_enrichment_system_values.csv',index=False);c.to_csv(out/'lipid_enrichment_contrasts.csv',index=False)
    atlas(s,c,out,w,n,ci,preview);fingerprint(s,out,w,n,ci,preview);contrasts(s,c,out,ci,preview);composition_density(s,out,w,n,preview);proximity(s,out,w,n,ci,preview)
    print(f'Wrote figures and tables to {out}')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('--out',type=Path,default=Path('aim1_figures/lipid_enrichment'));p.add_argument('--with-system',default=WITH);p.add_argument('--without-system',default=WITHOUT);a=p.parse_args();render(read(a.source,'system_statistics'),read(a.source,'system_comparisons'),a.out,a.with_system,a.without_system)

if __name__=='__main__':main()

