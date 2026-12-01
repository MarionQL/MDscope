#!/usr/bin/env python3
"""Plot saved MDscope lipid-contact statistics; no trajectory or bootstrap work."""
import argparse
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm, Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

WITH='synd4_glycolipids'; WITHOUT='synd4_no_glycolipids'
TEAL='#006971'; RUST='#aa4b26'; GREY='#9eafb6'; INK='#243443'; MISSING='#d9dddf'
D='difference_system2_minus_system1'; L='difference_ci_low'; H='difference_ci_high'
KEY=['level','leaflet','species_a','species_b','metric']
ORDER=['POPC','DPPC','POPE','POPI','POPS','PSM','DOPC','CHL1','CER160','GM1a','BGAL']
LABEL={'phosphatidylcholine':'PC','phosphatidylethanolamine':'PE','anionic_phospholipids':'Anionic PL','sphingomyelin':'SM','cholesterol':'Cholesterol','glycosphingolipids':'GSL','ceramide':'Ceramide'}
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':INK,'text.color':INK,'xtick.color':INK,'ytick.color':INK,'svg.fonttype':'none','pdf.fonttype':42,'savefig.dpi':260})
ABS=LinearSegmentedColormap.from_list('enrichment',[RUST,'#faf9f7',TEAL]); ABS.set_bad(MISSING)
DIFF=LinearSegmentedColormap.from_list('difference',[TEAL,'#faf9f7',RUST]); DIFF.set_bad(MISSING)
SEQ=LinearSegmentedColormap.from_list('count',['#faf9f7',TEAL]); SEQ.set_bad(MISSING)

def read(source,relative):
    if source.is_dir():
        for p in (source/relative,source/'project_summary'/relative):
            if p.is_file(): return pd.read_parquet(p)
        raise FileNotFoundError(relative)
    with ZipFile(source) as z:
        hits=[n for n in z.namelist() if n==relative or n.endswith('/'+relative)]
        if len(hits)!=1: raise FileNotFoundError(f'Expected one {relative}; found {len(hits)}')
        with z.open(hits[0]) as f: return pd.read_parquet(f)

def orient(c,w,n,d=D,l=L,h=H):
    c=c[((c.system_1==w)&(c.system_2==n))|((c.system_1==n)&(c.system_2==w))].copy()
    rev=c.system_1.eq(n)
    c.loc[rev,[d,l,h]]=-c.loc[rev,[d,h,l]].to_numpy(float)
    c[['system_1','system_2']]=[w,n]
    if 'probability_difference_gt_0' in c:
        # P(delta<0) cannot be recovered from P(delta>0) if ties occur.
        c.loc[rev,'probability_difference_gt_0']=np.nan
    c['ci_available']=np.isfinite(c[[l,h]]).all(axis=1)
    if (c[l]>c[h]).any(): raise ValueError('Invalid CI bounds')
    c['ci_excludes_zero']=c.ci_available & ((c[l]>0)|(c[h]<0))
    return c

def ci_label(*tables):
    levels=set()
    for t in tables:
        if 'ci_level' in t: levels.update(t.ci_level.dropna().unique())
    if len(levels)>1: raise ValueError(f'Mixed confidence levels: {levels}')
    return f'{100*float(next(iter(levels))):g}% CI' if levels else 'CI (level unspecified)'

def validate(s,c):
    for t,k in [(s,['system']+KEY),(c,KEY)]:
        if t.duplicated(k).any(): raise ValueError(f'Duplicate statistical identity: {k}')
        for metric in ('enrichment','pair_count_undirected'):
            q=t[t.metric.eq(metric)]
            vals=['mean','mean_ci_low','mean_ci_high'] if 'system' in t else [D,L,H]
            swapped=q.rename(columns={'species_a':'species_b','species_b':'species_a'})
            m=q.merge(swapped,on=k,suffixes=('_a','_b'))
            for v in vals:
                if not np.allclose(m[v+'_a'],m[v+'_b'],equal_nan=True): raise ValueError(f'Asymmetric {metric}: {v}')
    if (s.mean_ci_low>s.mean_ci_high).any(): raise ValueError('Invalid absolute CI bounds')

def save(fig,out,name):
    for ext in ('png','svg','pdf'): fig.savefig(out/f'{name}.{ext}',bbox_inches='tight',facecolor='white')
    plt.close(fig)

def names(s):
    q=s[np.isfinite(s['mean'])]; allnames=set(q.species_a)|set(q.species_b)
    return sorted(allnames,key=lambda a:(ORDER.index(a) if a in ORDER else len(ORDER),a))

def matrix(t,order,col):
    return t.pivot(index='species_a',columns='species_b',values=col).reindex(index=order,columns=order).to_numpy(float)

def atlas(s,c,level,metric,out,w,n,ci,annotate):
    s=s[(s.level==level)&(s.metric==metric)]; c=c[(c.level==level)&(c.metric==metric)]
    if not np.isfinite(s['mean']).any(): return
    enrichment=metric=='enrichment'; symmetric=metric!='neighbors_per_molecule'
    mx=float(s['mean'].max()); dm=max(1e-9,float(c[D].abs().max())) if np.isfinite(c[D]).any() else 1
    norm=TwoSlopeNorm(vmin=0,vcenter=1,vmax=max(2,mx)) if enrichment else Normalize(0,max(mx,1e-9))
    dn=Normalize(-dm,dm)
    fig,ax=plt.subplots(2,3,figsize=(13,9),layout='constrained',squeeze=False)
    for i,leaf in enumerate(['upper','lower']):
        a=s[s.leaflet.eq(leaf)]; b=c[c.leaflet.eq(leaf)]; order=names(a); labels=[LABEL.get(x,x) for x in order]
        for j,(t,col) in enumerate([(a[a.system.eq(w)],'mean'),(a[a.system.eq(n)],'mean'),(b,D)]):
            p=ax[i,j]; p.set_title(f'{chr(65+i*3+j)}  '+(['With glycolipids','Without glycolipids','Without − With'][j] if i==0 else ''),loc='left',fontweight='bold')
            if not order: p.text(.5,.5,'Unavailable',transform=p.transAxes,ha='center'); p.set_axis_off(); continue
            z=matrix(t,order,col); mask=np.triu(np.ones_like(z,bool),1) if symmetric else np.zeros_like(z,bool)
            im=p.imshow(np.ma.masked_invalid(z),cmap=DIFF if j==2 else ABS if enrichment else SEQ,norm=dn if j==2 else norm,interpolation='nearest')
            flags=matrix(t,order,'ci_excludes_zero') if j==2 else np.zeros_like(z)
            for r,k in np.ndindex(z.shape):
                if mask[r,k]: p.add_patch(plt.Rectangle((k-.5,r-.5),1,1,color='white',lw=0)); continue
                if not np.isfinite(z[r,k]): continue
                support=j==2 and flags[r,k]==1
                if annotate:
                    color='white' if abs((dn if j==2 else norm)(z[r,k])-.5)>.32 else INK
                    p.text(k,r,f'{z[r,k]:.2f}'+('*' if support else ''),ha='center',va='center',fontsize=7,color=color)
                elif support: p.scatter(k,r,s=14,c='black',edgecolors='white',linewidths=.35)
            p.set_xticks(range(len(order)),labels,rotation=45,ha='right'); p.set_yticks(range(len(order)),labels if j==0 else [])
            if j==0: p.set_ylabel(leaf.title()+' leaflet'+ ('\nReference lipid' if not symmetric else ''))
            if not symmetric: p.set_xlabel('Neighbor lipid')
            p.tick_params(length=0); p.spines[:].set_visible(False)
    title={'enrichment':'Contact enrichment (random mixing = 1)','neighbors_per_molecule':'Neighbors per reference molecule','pair_count_undirected':'Unique contacting molecule pairs / frame'}[metric]
    fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=ABS if enrichment else SEQ),ax=ax[:,:2],location='bottom',shrink=.66,label=title)
    fig.colorbar(plt.cm.ScalarMappable(norm=dn,cmap=DIFF),ax=ax[:,2],location='bottom',shrink=.83,label='Without − With')
    fig.suptitle(f'{level.title()} lipid organization · {title}\nGray: unavailable   |   '+('*' if annotate else 'Dot')+f': pointwise {ci} excludes zero',fontweight='bold',fontsize=13)
    stem={'enrichment':f'lipid_{level}_enrichment','neighbors_per_molecule':'lipid_neighbors_per_molecule','pair_count_undirected':'lipid_pair_counts'}[metric]
    save(fig,out,stem)

def forest(c,out,ci,top):
    q=c[(c.level=='species')&(c.metric=='enrichment')&(c.species_a<=c.species_b)&np.isfinite(c[D])].copy(); q['abs_delta']=q[D].abs()
    groups=[]
    for leaf in ['upper','lower']:
        a=q[q.leaflet.eq(leaf)]; yes=a[a.ci_excludes_zero]; other=a[~a.ci_excludes_zero].nlargest(top,'abs_delta'); groups.append(pd.concat([yes,other]).sort_values(D))
    if not any(len(a) for a in groups): return
    fig,axes=plt.subplots(2,1,figsize=(8, max(5,.28*sum(map(len,groups))+2.4)),gridspec_kw={'height_ratios':[max(2,len(x)) for x in groups]},layout='constrained',sharex=True)
    for ax,a,leaf in zip(axes,groups,['Upper','Lower']):
        ax.set_title(leaf+' leaflet',loc='left',fontweight='bold'); ax.axvline(0,ls='--',color=GREY); ax.grid(axis='x',alpha=.18)
        for y,(_,r) in enumerate(a.iterrows()):
            color=TEAL if r[H]<0 else RUST if r[L]>0 else GREY
            if r.ci_available: ax.hlines(y,r[L],r[H],color=color,lw=1.7); ax.vlines([r[L],r[H]],y-.09,y+.09,color=color)
            ax.scatter(r[D],y,s=25,facecolors=color if r.ci_available else 'none',edgecolors=color,zorder=3)
        ax.set_yticks(range(len(a)),a.species_a+' – '+a.species_b); ax.invert_yaxis(); ax.spines['left'].set_visible(False); ax.tick_params(axis='y',length=0)
    axes[-1].set_xlabel('Enrichment contrast (without − with)'); fig.suptitle(f'Lipid-pair enrichment contrasts · {ci}\nTeal: higher with | Rust: higher without | Gray: CI includes zero or unavailable (open marker)',fontsize=11,fontweight='bold'); save(fig,out,'lipid_enrichment_contrast_forest')

def fingerprint(s,out,w,n,ci):
    a=s[(s.level=='species')&(s.metric=='enrichment')&(s.leaflet=='upper')]; partners=names(a); refs=[(w,'GM1a',TEAL),(w,'BGAL','#c99549'),(n,'CER160',GREY)]
    records=[]
    for sys,ref,color in refs:
        t=a[(a.system==sys)&(a.species_a==ref)].set_index('species_b')
        for p in partners:
            if p in t.index and np.isfinite(t.loc[p,'mean']): records.append((sys,ref,p,color,t.loc[p]))
    if not records: return
    fig,ax=plt.subplots(figsize=(8,max(4,len(partners)*.52+1)),layout='constrained'); ax.axvline(1,ls='--',color=GREY); ax.grid(axis='x',alpha=.18)
    for sys,ref,p,color,r in records:
        y=partners.index(p)+(next(i for i,v in enumerate(refs) if v[:2]==(sys,ref))-1)*.22
        ax.scatter(r['mean'],y,color=color,s=35,zorder=3)
        if np.isfinite([r.mean_ci_low,r.mean_ci_high]).all(): ax.hlines(y,r.mean_ci_low,r.mean_ci_high,color=color,lw=1.6)
    ax.set_yticks(range(len(partners)),partners); ax.invert_yaxis(); ax.set_xlabel('Contact enrichment (random mixing = 1)'); ax.set_xlim(left=0); ax.legend(handles=[Line2D([],[],marker='o',color=c,label=f'{ref} ({"control" if sys==n else "with glycolipids"})') for sys,ref,c in refs],frameon=False,loc='upper center',bbox_to_anchor=(.5,-.12),ncol=3,fontsize=8); ax.set_title(f'Upper leaflet · glycolipid interaction fingerprint\nAbsolute means and {ci}; between-species comparisons descriptive',loc='left',fontweight='bold'); save(fig,out,'glycolipid_interaction_fingerprint')

def scalars(source,out,w,n):
    d,l,h='mean_difference_system2_minus_system1','mean_difference_ci_low','mean_difference_ci_high'
    try: a=read(source,'statistics/time_series/system_comparisons.parquet')
    except FileNotFoundError: print('No scalar comparisons; skipping scalar figure'); return
    metrics={'lipid_contact_pair_count':('All contacting pairs','Pairs / frame'),'lipid_contact_cross_leaflet_pair_count':('Cross-leaflet pairs','Pairs / frame'),'lipid_contact_leaflet_changes':('Leaflet assignment changes','Lipids / frame')}
    a=orient(a[a.metric.isin(metrics)&a.group.isna()],w,n,d,l,h)
    if a.metric.duplicated().any(): raise ValueError('Duplicate scalar identities')
    a.to_csv(out/'lipid_contact_scalar_contrasts.csv',index=False)
    a=a[np.isfinite(a[d])];
    if a.empty: return
    fig,axes=plt.subplots(len(a),1,figsize=(7,1.65*len(a)+1),layout='constrained',squeeze=False)
    for ax,(_,r) in zip(axes[:,0],a.iterrows()):
        label,unit=metrics[r.metric]; color=TEAL if r[h]<0 else RUST if r[l]>0 else GREY
        ax.axvline(0,ls='--',color=GREY); ax.scatter(r[d],0,color=color if r.ci_available else 'none',edgecolor=color)
        if r.ci_available: ax.hlines(0,r[l],r[h],color=color,lw=2)
        ax.set_yticks([]); ax.set_ylim(-.5,.5); ax.set_title(label,loc='left',fontweight='bold'); ax.set_xlabel(f'Without − With ({unit})'); ax.spines['left'].set_visible(False)
    fig.suptitle(f'Lipid contact scalar contrasts · {ci_label(a)}'); save(fig,out,'lipid_contact_scalar_contrasts')

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('source',type=Path); p.add_argument('--out',type=Path,default=Path('aim1_figures/lipid_contacts')); p.add_argument('--with-system',default=WITH); p.add_argument('--without-system',default=WITHOUT); p.add_argument('--top',type=int,default=5); p.add_argument('--annotate',action='store_true'); args=p.parse_args()
    out=args.out; out.mkdir(parents=True,exist_ok=True); w,n=args.with_system,args.without_system
    s=read(args.source,'statistics/lipid_contacts/system_statistics.parquet'); s=s[s.system.isin([w,n])].copy(); c=orient(read(args.source,'statistics/lipid_contacts/system_comparisons.parquet'),w,n)
    if set(s.system)!={w,n} or c.empty: raise ValueError('Requested conditions or comparison missing')
    validate(s,c); ci=ci_label(s,c); s.to_csv(out/'lipid_contact_system_values.csv',index=False); c.to_csv(out/'lipid_contact_contrasts.csv',index=False)
    for level in ['species','class']: atlas(s,c,level,'enrichment',out,w,n,ci,args.annotate)
    for metric in ['neighbors_per_molecule','pair_count_undirected']: atlas(s,c,'species',metric,out,w,n,ci,args.annotate)
    forest(c,out,ci,args.top); fingerprint(s,out,w,n,ci); scalars(args.source,out,w,n)
    print(f'Figures and tables: {out}')
if __name__=='__main__': main()

