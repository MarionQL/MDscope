#!/usr/bin/env python3
"""Aim 1 integrated residue response figures from saved MDscope statistics.
Requires numpy, pandas, matplotlib, pyarrow. No new inference or trajectory reads.
"""
import argparse, json, re
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

WITH='synd4_glycolipids'; WITHOUT='synd4_no_glycolipids'
DELTA='difference_system2_minus_system1'; LO='difference_ci_low'; HI='difference_ci_high'
TEAL='#006971'; RUST='#aa4b26'; INK='#142c39'; GRAY='#d7dcdf'; FAINT='#f6f7f7'
AA=dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))
# Exact saved profile identifiers; extra observables are kept in the raw CSV.
SPEC=[('Structure','dssp_helix_occupancy','Helix occupancy','fraction'),('Structure','dssp_sheet_occupancy','Sheet occupancy','fraction'),('Structure','dssp_coil_occupancy','Coil occupancy','fraction'),('Motion','rmsf','RMSF','source units'),('Membrane','residue_membrane_distance__cer160_only__fraction_frames_within_cutoff','Ceramide contact occupancy','fraction'),('Membrane','residue_membrane_distance__cer160_only__mean_min_distance_A','Ceramide minimum distance','Å'),('Membrane','residue_membrane_distance__full_membrane__fraction_frames_within_cutoff','Membrane contact occupancy','fraction'),('Membrane','residue_membrane_distance__full_membrane__mean_min_distance_A','Membrane minimum distance','Å'),('Occlusion','residue_occlusion__protein','Protein occlusion','fraction'),('Occlusion','residue_occlusion__hs','HS occlusion','fraction'),('Occlusion','residue_occlusion__lipid','Lipid occlusion','fraction'),('Hydration','residue_water_coordination__all','Water coordination','source units'),('Accessibility','sasa_mean__environment','Environmental SASA','nm²'),('Accessibility','sasa_buried_nm2__environment','Buried SASA','nm²')]
FAMILIES=list(dict.fromkeys(x[0] for x in SPEC)); PROFILES=[x[1] for x in SPEC]; LABELS=[x[2] for x in SPEC]
KEY=['system_1','system_2','profile','position_label']

def read(source,name,optional=False):
    rel='statistics/profiles/'+name
    if source.is_dir():
        candidates=[source/rel,source/'project_summary'/rel,source/'profiles'/name,source/name]
        p=next((p for p in candidates if p.is_file()),None)
        if p is None:
            if optional:return None
            raise FileNotFoundError(f'Cannot find {rel} below {source}')
        return json.loads(p.read_text()) if name.endswith('.json') else pd.read_parquet(p)
    with ZipFile(source) as z:
        paths=[n for n in z.namelist() if n==rel or n.endswith('/'+rel)]
        if not paths and optional:return None
        if len(paths)!=1:raise ValueError(f'Expected one {rel}; found {paths}')
        with z.open(paths[0]) as f:return json.load(f) if name.endswith('.json') else pd.read_parquet(f)

def orient(df):
    d=df.loc[df.system_1.eq(WITH)&df.system_2.eq(WITHOUT)].copy()
    r=df.loc[df.system_1.eq(WITHOUT)&df.system_2.eq(WITH)].copy()
    r['system_1']=WITH;r['system_2']=WITHOUT
    r[DELTA]=-r[DELTA];r[[LO,HI]]=-r[[HI,LO]].to_numpy()
    if 'standardized_effect' in r:r['standardized_effect']=-r.standardized_effect
    for a,b in [('probability_difference_gt_0','probability_difference_lt_0')]:
        if a in r and b in r:r[[a,b]]=r[[b,a]].to_numpy()
    out=pd.concat([d,r],ignore_index=True)
    if out.duplicated(KEY).any():raise ValueError('Duplicate contrast identities after orientation')
    return out

def prepare(matrix, comparisons, means, offset, length):
    d=orient(matrix); c=orient(comparisons)
    d=d.loc[d.chain.isin(['PROA','PROB'])].copy()
    if d.empty:raise ValueError('No matching PROA/PROB response data')
    parsed=d.position_label.str.extract(r'^(PRO[AB]):([A-Za-z]+)(\d+)$')
    if parsed.isna().any().any() or not parsed[0].eq(d.chain).all() or not parsed[2].astype(int).eq(d.resid).all():raise ValueError('Invalid residue identities')
    d['resname']=parsed[1].str.upper();d['seq']=d.resid-offset*d.chain.eq('PROB')
    if not d.seq.between(1,length).all():raise ValueError('Invalid sequence numbering; check --b-offset and --length')
    ids=d[['chain','seq','resname']].drop_duplicates()
    if ids.duplicated(['chain','seq']).any():raise ValueError('Conflicting residue names')
    a=ids[ids.chain=='PROA'].set_index('seq').resname;b=ids[ids.chain=='PROB'].set_index('seq').resname
    common=a.index.intersection(b.index)
    if not len(common) or not a.loc[common].eq(b.loc[common]).all():raise ValueError('Protomer alignment failed; check residue mapping')
    if d.duplicated(['chain','seq','profile']).any():raise ValueError('Duplicate residue profile')
    extra=[x for x in ['ci_level','p_value','q_value','bootstrap_draws','probability_difference_gt_0','probability_difference_lt_0'] if x in c and x not in d]
    d=d.merge(c[KEY+extra],on=KEY,how='left',validate='one_to_one')
    for system, label in [(WITH,'mean_with'),(WITHOUT,'mean_without')]:
        m=means.loc[means.system.eq(system),['profile','position_label','mean']].rename(columns={'mean':label})
        d=d.merge(m,on=['profile','position_label'],how='left',validate='many_to_one')
    d['ci_available']=np.isfinite(d[LO])&np.isfinite(d[HI])&np.isfinite(d[DELTA])&(d[LO]<=d[HI])
    d['supported']=d.ci_available&((d[LO]>0)|(d[HI]<0))
    d['family']=d.profile.map({p:f for f,p,_,_ in SPEC})
    return d

def evidence(d,length,minimum,families_min,top):
    rows=[]; regions=[]; summaries=[]
    for ch in ['PROA','PROB']:
        q=d[d.chain.eq(ch)&d.profile.isin(PROFILES)]
        g=q.groupby(['seq','family'])[['ci_available','supported']].any()
        idx=pd.MultiIndex.from_product([range(1,length+1),FAMILIES],names=['seq','family'])
        g=g.reindex(idx,fill_value=False).reset_index()
        wide=g.groupby('seq')[['ci_available','supported']].sum().rename(columns={'ci_available':'available_families','supported':'responsive_families'})
        wide['responsive_fraction']=wide.responsive_families/wide.available_families.replace(0,np.nan)
        wide['chain']=ch;rows.append(wide.reset_index())
        masks=[('multi_family',wide.responsive_families.ge(families_min).to_numpy())]
        # Single-family stretches are retained separately, irrespective of multi-family overlap.
        for fam in FAMILIES:
            masks.append((fam,g[g.family.eq(fam)].supported.to_numpy()))
        for kind,mask in masks:
            ix=np.flatnonzero(mask)
            for block in np.split(ix,np.where(np.diff(ix)!=1)[0]+1):
                if len(block)<minimum:continue
                lo,hi=int(block[0]+1),int(block[-1]+1); sub=wide.loc[lo:hi]
                ident=f'{ch}:{lo}-{hi}:{kind}'
                names=q[['seq','resname']].drop_duplicates().set_index('seq').resname
                seq=''.join(AA.get(names.get(i),'X') for i in range(lo,hi+1))
                regions.append(dict(region_id=ident,chain=ch,start=lo,end=hi,length=len(block),kind=kind,sequence=seq,integrated_evidence=int(sub.responsive_families.sum()),mean_responsive_fraction=sub.responsive_fraction.mean(),mean_available_families=sub.available_families.mean()))
                for fam,p,label,unit in SPEC:
                    s=q[q.profile.eq(p)&q.seq.between(lo,hi)]; valid=s[s.ci_available]; sup=s[s.supported]
                    up=int((sup[HI]<0).sum()); down=int((sup[LO]>0).sum())
                    summaries.append(dict(region_id=ident,family=fam,profile=p,observable=label,unit=unit,n_residues=len(block),n_raw=int(np.isfinite(s[DELTA]).sum()),n_ci=len(valid),n_higher_with=up,n_lower_with=down,mean_raw_delta=s[DELTA].mean(),mean_with=s.mean_with.mean(),mean_without=s.mean_without.mean(),direction='mixed' if up and down else 'higher_with' if up else 'lower_with' if down else 'no_supported_difference' if len(valid) else 'unavailable'))
    r=pd.DataFrame(regions,columns=['region_id','chain','start','end','length','kind','sequence','integrated_evidence','mean_responsive_fraction','mean_available_families'])
    for metric in ['length','integrated_evidence','mean_responsive_fraction']:
        r['rank_'+metric]=r.groupby(['chain','kind'])[metric].rank(method='min',ascending=False)
    r['show']=False
    for _,q in r[r.kind.eq('multi_family')].groupby('chain'):
        for m in ['length','integrated_evidence','mean_responsive_fraction']:
            r.loc[q.sort_values([m,'start'],ascending=[False,True]).head(top).index,'show']=True
    return pd.concat(rows,ignore_index=True),r,pd.DataFrame(summaries,columns=['region_id','family','profile','observable','unit','n_residues','n_raw','n_ci','n_higher_with','n_lower_with','mean_raw_delta','mean_with','mean_without','direction'])

def save(fig,out,name):
    for ext in ('png','svg','pdf'):fig.savefig(out/f'{name}.{ext}',dpi=260,bbox_inches='tight',facecolor='white')
    plt.close(fig)

def marks(ax,length,hs,tm,header=False):
    for s in hs:ax.axvline(s,color='#526c79',lw=.7,ls=':',alpha=.85)
    for s in (tm[0]-.5,tm[1]+.5):ax.axvline(s,color='#526c79',lw=.8,ls='--')
    if header:
        ax.text(np.mean(hs),1.035,'HS attachment sites',ha='center',fontsize=8,transform=ax.get_xaxis_transform(),color=INK)
        ax.text(np.mean(tm),1.035,'TM',ha='center',fontsize=8,transform=ax.get_xaxis_transform(),color=INK)
    ax.set_xlim(.5,length+.5)

def atlas(d,out,length,hs,tm,ci_only):
    cmap=LinearSegmentedColormap.from_list('effect',[TEAL,FAINT,RUST]);cmap.set_bad(GRAY)
    fig,axes=plt.subplots(2,1,figsize=(13,8),sharex=True,layout='constrained')
    for ax,ch in zip(axes,['PROA','PROB']):
        q=d[d.chain.eq(ch)]; grid=lambda col:q.pivot(index='profile',columns='seq',values=col).reindex(index=PROFILES,columns=range(1,length+1))
        v=grid('standardized_effect').to_numpy(float); support=grid('supported').eq(True).to_numpy(); available=grid('ci_available').eq(True).to_numpy()
        if ci_only:
            v=np.where(available&np.isfinite(v),np.where(support,v,0),np.nan)
        im=ax.imshow(v,aspect='auto',interpolation='nearest',extent=(.5,length+.5,len(SPEC)-.5,-.5),vmin=-3,vmax=3,cmap=cmap)
        # CI-supported effects with undefined scaling still appear as dots on gray.
        yy,xx=np.where(support);ax.scatter(xx+1,yy,s=3,c='#17242a',linewidths=0)
        for i in range(1,len(SPEC)):
            if SPEC[i][0]!=SPEC[i-1][0]:ax.axhline(i-.5,color='white',lw=2)
        ax.set_yticks(range(len(SPEC)),LABELS,fontsize=9);ax.set_title(ch,loc='left',fontweight='bold',pad=18);marks(ax,length,hs,tm,True)
    axes[-1].set_xlabel('SDC4 sequence position'); cb=fig.colorbar(im,ax=axes,shrink=.7,pad=.02,extend='both');cb.set_label('Saved standardized difference (without − with)')
    fig.suptitle('CI-supported residue response' if ci_only else 'Integrated residue-response atlas',fontweight='bold',fontsize=15)
    handles=[Patch(facecolor=TEAL,label='Higher with glycolipids'),Patch(facecolor=RUST,label='Higher without glycolipids'),Patch(facecolor=GRAY,label='Unavailable'+(' effect or CI' if ci_only else ' standardized effect')),Line2D([],[],marker='.',ls='',color=INK,label='Pointwise CI excludes zero')]
    axes[0].legend(handles=handles,loc='lower left',bbox_to_anchor=(0,1.10),ncol=4,frameon=False,fontsize=8)
    save(fig,out,'residue_response_ci_atlas' if ci_only else 'residue_response_atlas')

def hotspots(e,r,s,out,length,hs,tm):
    shown=r[r.show].sort_values(['chain','start']); n=len(shown)
    fig=plt.figure(figsize=(13,5.8+max(n,1)*.29),layout='constrained'); gs=fig.add_gridspec(3,1,height_ratios=[1,1,max(1.2,n*.24)])
    for j,ch in enumerate(['PROA','PROB']):
        ax=fig.add_subplot(gs[j]);q=e[e.chain.eq(ch)]; ax.bar(q.seq,q.available_families,color='#e2e7e9',width=.94,label='Families with available CI');ax.bar(q.seq,q.responsive_families,color=TEAL,width=.94,label='Families with CI excluding zero');
        for row in shown[shown.chain.eq(ch)].itertuples():
            ax.axvspan(row.start-.5,row.end+.5,facecolor='none',edgecolor=RUST,lw=1.1);ax.text((row.start+row.end)/2,6.15,f'{row.start}–{row.end}',fontsize=7,ha='center',color=RUST)
        ax.set_ylim(0,7);ax.set_yticks([0,2,4,6]);ax.set_ylabel('Families');ax.set_title(ch,loc='left',fontweight='bold');marks(ax,length,hs,tm);ax.grid(axis='y',alpha=.15)
        if j==0:ax.legend(loc='upper right',frameon=False,ncol=2,fontsize=8)
        if j==1:ax.set_xlabel('SDC4 sequence position · dotted: HS sites · dashed: TM boundaries')
    ax=fig.add_subplot(gs[2]);ax.set_title('Direction of CI-supported changes with glycolipids in selected regions',loc='left',fontweight='bold',pad=12)
    if not n:ax.text(.5,.5,'No multi-family regions meet the selected criteria.\nSingle-family stretches are retained in the CSV.',ha='center',va='center',transform=ax.transAxes);ax.axis('off')
    else:
        for y,row in enumerate(shown.itertuples()):
            q=s[s.region_id.eq(row.region_id)].set_index('profile')
            for x,p in enumerate(PROFILES):
                v=q.loc[p]; up=int(v.n_higher_with); down=int(v.n_lower_with); avail=int(v.n_ci)
                color='#bda6a0' if up and down else TEAL if up else RUST if down else FAINT if avail else GRAY
                ax.add_patch(plt.Rectangle((x-.48,y-.46),.96,.92,color=color,linewidth=0));txt=f'↑{up} ↓{down}' if up and down else f'↑{up}' if up else f'↓{down}' if down else '—' if avail else 'NA'
                ax.text(x,y,txt,ha='center',va='center',fontsize=8,color='white' if up or down else INK)
        ax.set_xlim(-.5,len(PROFILES)-.5);ax.set_ylim(n-.5,-.5);ax.set_yticks(range(n),[f'{v.chain} {v.start}–{v.end}' for v in shown.itertuples()]);ax.set_xticks(range(len(PROFILES)),LABELS,rotation=40,ha='right',fontsize=8);ax.tick_params(length=0)
        ax.set_xlabel('↑ higher with glycolipids; ↓ lower with glycolipids; number = supported residues; — no support; NA no CI',fontsize=9)
    fig.suptitle('Integrated response hotspots · exploratory pointwise evidence, not region-level inference',fontsize=14,fontweight='bold');save(fig,out,'residue_response_hotspots')

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('--out',type=Path,default=Path('aim1_figures/residue_response'));p.add_argument('--b-offset',type=int,default=270);p.add_argument('--length',type=int,default=198);p.add_argument('--hs',type=int,nargs='+',default=[39,61,63]);p.add_argument('--tm',type=int,nargs=2,default=[150,170]);p.add_argument('--min-region',type=int,default=4);p.add_argument('--min-families',type=int,default=2);p.add_argument('--top',type=int,default=2);a=p.parse_args()
    if a.min_region<4 or not 2<=a.min_families<=6 or a.top<1:p.error('min-region >=4, min-families 2–6, top >=1 required')
    if not all(1<=x<=a.length for x in a.hs+a.tm) or a.tm[0]>a.tm[1]:p.error('Invalid sequence annotations')
    manifest=read(a.source,'residue_response_manifest.json',True)
    if manifest is not None and manifest.get('status')!='complete':raise ValueError('Residue response manifest is not complete')
    if manifest is None:print('Warning: no residue-response manifest; saved data provenance unverified')
    d=prepare(read(a.source,'residue_response_matrix.parquet'),read(a.source,'system_comparisons.parquet'),read(a.source,'system_profiles.parquet'),a.b_offset,a.length)
    missing=set(PROFILES)-set(d.profile);print('Missing primary profiles:',sorted(missing))
    a.out.mkdir(parents=True,exist_ok=True);e,r,s=evidence(d,a.length,a.min_region,a.min_families,a.top)
    for name,q in [('raw_values',d),('family_evidence',e),('regions',r),('region_metrics',s)]:q.to_csv(a.out/f'residue_response_{name}.csv',index=False)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'text.color':INK,'axes.labelcolor':INK,'svg.fonttype':'none'})
    atlas(d,a.out,a.length,a.hs,a.tm,False);atlas(d,a.out,a.length,a.hs,a.tm,True);hotspots(e,r,s,a.out,a.length,a.hs,a.tm);print('Wrote',a.out)
if __name__=='__main__':main()

