#!/usr/bin/env python3
"""Plot saved MDscope DSSP occupancies, state diversity and pointwise CI runs.
Run: python aim1_dssp_profiles.py project_summary --out aim1_figures
No trajectory access or new statistical inference. Requires numpy pandas matplotlib pyarrow.
"""
import argparse
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.colors import LinearSegmentedColormap

WITH, WITHOUT = 'synd4_glycolipids', 'synd4_no_glycolipids'
SYSTEMS = [WITH, WITHOUT]
COLORS = ['#006971', '#aa4b26']
STATES = ['helix','sheet','coil']
PROFILES = ['dssp_'+s+'_occupancy' for s in STATES]
DELTA = 'difference_system2_minus_system1'
AA = dict(zip('ALA ARG ASN ASP CYS GLN GLU GLY HIS ILE LEU LYS MET PHE PRO SER THR TRP TYR VAL'.split(),'ARNDCQEGHILKMFPSTWYV'))

def read(source, name):
    name='profiles/'+name+'.parquet'
    if source.is_dir():
        root=source/'statistics' if (source/'statistics').is_dir() else source
        return pd.read_parquet(root/name)
    with ZipFile(source) as z:
        matches=[n for n in z.namelist() if n.endswith('/statistics/'+name) or n=='statistics/'+name]
        if len(matches)!=1: raise ValueError(f'Expected one {name}, found {matches}')
        with z.open(matches[0]) as f: return pd.read_parquet(f)

def labels(df, offset):
    df=df[df.profile.isin(PROFILES)].copy()
    m=df.position_label.str.extract(r'^PRO([AB]):([A-Za-z]+)(\d+)$')
    if df.empty or m.isna().any().any(): raise ValueError('Missing or unexpected DSSP residue labels; expected PROA:ALA1 etc.')
    df['chain']=m[0]; df['resname']=m[1]; df['resid']=m[2].astype(int)
    df['seq']=df.resid-offset*df.chain.eq('B')
    if not df.seq.between(1,198).all(): raise ValueError('Sequence positions outside 1–198; check --b-offset')
    df['state']=df.profile.str.split('_').str[1]
    return df

def identity(df):
    q=df[['chain','seq','resname']].drop_duplicates()
    if q.duplicated(['chain','seq']).any(): raise ValueError('Conflicting residue identities')
    a=q[q.chain=='A'].set_index('seq').resname.sort_index(); b=q[q.chain=='B'].set_index('seq').resname.sort_index()
    if not a.equals(b): raise ValueError('Protomer sequences differ; inspect topology labels/offset')
    return q

def entropy(p):
    p=np.asarray(p,float)
    return -np.sum(p*np.log(np.where(p>0,p,1)),axis=-1)/np.log(3)

def diversity(rep):
    keys=['system','replicate','chain','seq','resname']
    p=rep.pivot(index=keys,columns='state',values='value').reindex(columns=STATES)
    good=p.notna().all(axis=1)&p.ge(0).all(axis=1)&p.le(1).all(axis=1)&np.isclose(p.sum(axis=1),1,atol=1e-5)
    if not good.all(): print(f'Excluded {(~good).sum()} incomplete/non-normalized replica-residue rows')
    p=p[good]; p['entropy']=entropy(p[STATES]); p=p.reset_index()
    g=p.groupby(['system','chain','seq','resname'])
    q=g[STATES+['entropy']].mean().rename(columns={'entropy':'within_entropy'})
    q['n_replicates']=g.size(); q.loc[q.n_replicates.ne(3),STATES+['within_entropy']]=np.nan
    q['pooled_entropy']=entropy(q[STATES]); q['replica_disagreement']=(q.pooled_entropy-q.within_entropy).clip(lower=0)
    q['dominant_occupancy']=q[STATES].max(axis=1,skipna=False)
    q['dominant_state']=q[STATES].fillna(-1).idxmax(axis=1).where(q.dominant_occupancy.notna())
    return q.reset_index(),p

def runs(seq, mask, minimum=4):
    seq=np.asarray(seq,int); ix=np.flatnonzero(np.asarray(mask,bool)); out=[]
    for part in np.split(ix,np.flatnonzero(np.diff(seq[ix])!=1)+1):
        if len(part)>=minimum: out.append((int(seq[part[0]]),int(seq[part[-1]]),part))
    return out

def sequence(q, lo, hi):
    s=q.drop_duplicates('seq').set_index('seq').resname
    return ''.join(AA.get(s.get(i),'X') for i in range(lo,hi+1))

def region_record(q,lo,hi,**kwargs):
    s=sequence(q,lo,hi)
    return dict(start=lo,end=hi,length=hi-lo+1,sequence=s,proline=s.count('P'),glycine=s.count('G'),acidic=sum(s.count(x) for x in 'DE'),basic=sum(s.count(x) for x in 'KR'),**kwargs)

def ci_regions(comp, minimum):
    records=[]
    for (chain,state),q in comp.groupby(['chain','state']):
        q=q.sort_values('seq'); lo=q.difference_ci_low; hi=q.difference_ci_high
        for sign,mask in [('without_higher',lo.gt(0)),('with_higher',hi.lt(0))]:
            for a,b,ix in runs(q.seq,mask,minimum):
                records.append(region_record(q,a,b,chain=chain,state=state,direction=sign,mean_delta=q.iloc[ix][DELTA].mean(),ci_level=q.iloc[ix].ci_level.iloc[0]))
    out = pd.DataFrame(records,columns=['chain','state','direction','start','end','length','sequence','mean_delta','ci_level','proline','glycine','acidic','basic'])
    out['mean_abs_delta'] = out.mean_delta.abs()
    out['integrated_abs_delta'] = out.mean_abs_delta * out.length
    for metric in ('length','mean_abs_delta','integrated_abs_delta'):
        out['rank_'+metric] = out.groupby(['chain','state','direction'])[metric].rank(method='min',ascending=False)
    return out

def rank_regions(q,minimum,top,entropy_threshold=.5,persistence_threshold=.9):
    """Maximal contiguous threshold-qualified runs; no maximum length."""
    records=[]
    for (system,chain),g in q.groupby(['system','chain']):
        g=g.sort_values('seq')
        for metric,threshold in [('within_entropy',entropy_threshold),('dominant_occupancy',persistence_threshold)]:
            for state in (STATES if metric=='dominant_occupancy' else ['mixed']):
                mask=g[metric].ge(threshold) & np.isfinite(g[metric])
                if state!='mixed': mask &= g.dominant_state.eq(state)
                for lo,hi,ix in runs(g.seq,mask,minimum):
                    score=float(g.iloc[ix][metric].mean())
                    records.append(region_record(g,lo,hi,system=system,chain=chain,metric=metric,score=score,dominant_state=state,threshold=threshold))
    out=pd.DataFrame(records,columns=['system','chain','metric','start','end','length','score','dominant_state','threshold','sequence','proline','glycine','acidic','basic'])
    groups=out.groupby(['system','chain','metric'])
    for metric in ('length','score'):
        out['rank_'+metric]=groups[metric].rank(method='min',ascending=False)
    out['label_on_plot']=(out.rank_length<=top)|(out.rank_score<=top)
    return out

def domain(ax, *, hs_label=False):
    ax.axvspan(149.5,170.5,color='#d9e4ea',alpha=.65,zorder=0)
    for site in (39,61,63): ax.axvline(site,color='#82949c',ls=':',lw=.8,zorder=0)
    ax.set_xlim(.5,198.5); ax.grid(axis='y',alpha=.18)

DOMAIN_LEGEND = [Line2D([0],[0],color='#82949c',ls=':',label='HS attachment sites'),
                 Patch(facecolor='#d9e4ea',label='TM region')]
STATE_COLORS = {'helix':'#006971','sheet':'#c99549','coil':'#9eb0bb'}

def figure_legend(fig, handles, ncol):
    fig.legend(handles=handles,loc='upper center',bbox_to_anchor=(.5,.99),ncol=ncol,frameon=False,fontsize=8)

def redistribution(comp, minimum):
    # Gain/loss is expressed WITH glycolipids; saved contrast is WITHOUT minus WITH.
    records=[]
    for ch,g in comp.groupby('chain'):
        lo=g.pivot(index='seq',columns='state',values='difference_ci_low').reindex(columns=STATES)
        hi=g.pivot(index='seq',columns='state',values='difference_ci_high').reindex_like(lo)
        d=g.pivot(index='seq',columns='state',values=DELTA).reindex_like(lo)
        lev=g.pivot(index='seq',columns='state',values='ci_level').reindex_like(lo)
        for gain in STATES:
            for loss in STATES:
                if gain==loss: continue
                valid=(hi[gain]<0)&(lo[loss]>0)&(d[gain]<0)&(d[loss]>0)&lev[gain].notna()&lev[gain].eq(lev[loss])
                for level in sorted(lev.loc[valid,gain].unique()):
                    for a,b,ix in runs(lo.index,valid&lev[gain].eq(level),minimum):
                        records.append(region_record(g,a,b,chain=ch,gain=gain,loss=loss,ci_level=level,
                            mean_gain_with=float(-d[gain].iloc[ix].mean()),mean_loss_with=float(d[loss].iloc[ix].mean())))
    r=pd.DataFrame(records,columns=['chain','gain','loss','start','end','length','sequence','ci_level','mean_gain_with','mean_loss_with','proline','glycine','acidic','basic'])
    r['mean_paired_effect']=(r.mean_gain_with+r.mean_loss_with)/2
    r['integrated_effect']=r.mean_paired_effect*r.length
    for metric in ('length','mean_paired_effect','integrated_effect'):
        r['rank_'+metric]=r.groupby('chain')[metric].rank(method='min',ascending=False)
    return r

def select_regions(g,top,score='score'):
    if g.empty: return g
    return pd.concat([g.sort_values(['length',score,'start'],ascending=[False,False,True]).head(top),
                      g.sort_values([score,'length','start'],ascending=[False,False,True]).head(top)]).drop_duplicates()

def bracket(ax, start,end,y,color,label=True):
    # y in axes coordinates; x in sequence coordinates.
    tr=ax.get_xaxis_transform()
    ax.plot([start-.5,start-.5,end+.5,end+.5],[y-.025,y,y,y-.025],transform=tr,color=color,lw=1,clip_on=False)
    if label: ax.text((start+end)/2,y+.008,f'{start}–{end}',transform=tr,ha='center',va='bottom',fontsize=7,color=color,clip_on=False)

def finish(fig,out,name):
    for ext in ('png','pdf','svg'): fig.savefig(out/f'{name}.{ext}',bbox_inches='tight',facecolor='white',pad_inches=.08)
    plt.close(fig)

def plot(rep,sys,comp,div,regions,ranked,red,out,top=3,minimum=4,entropy_threshold=.5,persistence_threshold=.9):
    plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#273d49','text.color':'#142c39','xtick.color':'#273d49','ytick.color':'#273d49','savefig.dpi':260,'svg.fonttype':'none'})
    legend=[Line2D([0],[0],color=c,lw=2,label=l) for c,l in zip(COLORS,['With glycolipids','Without glycolipids'])]
    fig,axes=plt.subplots(3,2,figsize=(9,6),sharex=True,sharey=True,layout='constrained')
    for i,state in enumerate(STATES):
        for j,ch in enumerate('AB'):
            ax=axes[i,j]; ax.set_ylim(-.03,1.03); domain(ax, hs_label=(i==0))
            for system,c in zip(SYSTEMS,COLORS):
                r=rep[(rep.state==state)&(rep.chain==ch)&(rep.system==system)]
                for _,g in r.groupby('replicate'):
                    g=g.set_index('seq').reindex(range(1,199)); ax.plot(g.index,g.value,color=c,lw=.6,alpha=.25)
                g=sys[(sys.state==state)&(sys.chain==ch)&(sys.system==system)].set_index('seq').reindex(range(1,199))
                ax.plot(g.index,g['mean'],color=c,lw=1.4)
            ax.set_title(f'{chr(65+2*i+j)}  PRO{ch} · {state.capitalize()}',loc='left',fontweight='bold')
            if j==0: ax.set_ylabel('Occupancy')
            if i==2: ax.set_xlabel('SDC4 sequence position')
    fig.set_layout_engine(None); fig.subplots_adjust(top=.87,bottom=.10,left=.09,right=.98,hspace=.36,wspace=.16); figure_legend(fig,legend+DOMAIN_LEGEND,4)
    finish(fig,out,'dssp_occupancy')
    fig,axes=plt.subplots(3,2,figsize=(9,6),sharex=True,sharey=True,layout='constrained')
    for i,state in enumerate(STATES):
        for j,ch in enumerate('AB'):
            ax=axes[i,j]; ax.set_ylim(-1.04,1.04); domain(ax, hs_label=(i==0)); ax.axhline(0,color='#82949c',lw=.8)
            g=comp[(comp.state==state)&(comp.chain==ch)].set_index('seq').reindex(range(1,199)); x=g.index.to_numpy(float); d=g[DELTA].to_numpy(float); lo=g.difference_ci_low.to_numpy(float); hi=g.difference_ci_high.to_numpy(float)
            ax.fill_between(x,lo,hi,color='#aab9bf',alpha=.32); ax.plot(x,d,color='#657982',lw=.8)
            for mask,c in [(hi<0,COLORS[0]),(lo>0,COLORS[1])]: ax.scatter(x[mask],d[mask],color=c,s=8,zorder=4)
            rr=regions[(regions.chain==ch)&(regions.state==state)]
            for k,r in enumerate(rr.itertuples()):
                c=COLORS[0 if r.direction=='with_higher' else 1]; ax.axvspan(r.start-.5,r.end+.5,color=c,alpha=.12); ax.text((r.start+r.end)/2,.96-.16*(k%2),f'{r.start}–{r.end}',color=c,ha='center',va='top',fontsize=7)
            ax.set_title(f'{chr(65+2*i+j)}  PRO{ch} · {state.capitalize()}',loc='left',fontweight='bold')
            if j==0: ax.set_ylabel('Δ occupancy')
            if i==2: ax.set_xlabel('SDC4 sequence position')
    level=comp.ci_level.dropna().unique(); caption=f'{100*level[0]:g}% pointwise CI' if len(level)==1 else 'Pointwise CI (see CSV for levels)'
    fig.set_layout_engine(None); fig.subplots_adjust(top=.86,bottom=.10,left=.09,right=.98,hspace=.36,wspace=.16)
    figure_legend(fig,[Line2D([0],[0],color=COLORS[0],marker='o',linestyle='none',label='Higher with'),Line2D([0],[0],color=COLORS[1],marker='o',linestyle='none',label='Higher without'),Line2D([0],[0],color='#aab9bf',lw=5,label=caption)]+DOMAIN_LEGEND,5)
    finish(fig,out,'dssp_contrasts')
    # Independent shared scales by metric. Reserve separate annotation lanes above data.
    fig,axes=plt.subplots(2,2,figsize=(11,6.3),sharex=True)
    for i,(metric,label) in enumerate([('within_entropy','Secondary-structure diversity'),('replica_disagreement','Replica disagreement')]):
        vals=div[metric].to_numpy(float); finite=vals[np.isfinite(vals)]
        ymax=min(1.,max(.25,np.ceil((finite.max() if len(finite) else 0)*5)/5))
        if i==0: ymax=max(ymax,entropy_threshold)
        for j,ch in enumerate('AB'):
            ax=axes[i,j]; domain(ax); ax.set_ylim(-.02,ymax*1.03)
            for k,(system,c) in enumerate(zip(SYSTEMS,COLORS)):
                g=div[(div.chain==ch)&(div.system==system)].set_index('seq').reindex(range(1,199))
                ax.plot(g.index,g[metric],color=c,lw=1.15)
                if i==0:
                    rr=ranked[(ranked.chain==ch)&(ranked.system==system)&(ranked.metric==metric)]
                    rr=select_regions(rr,top)
                    for r in rr.itertuples():
                        ax.axvspan(r.start-.5,r.end+.5,color=c,alpha=.10)
                    # Only longest and strongest labels in distinct lanes; all selections in CSV.
                    if len(rr):
                        chosen=rr.sort_values(['length','score','start'],ascending=[False,False,True]).iloc[0]
                        bracket(ax,chosen.start,chosen.end,1.04+k*.14,c)
                        strongest=rr.sort_values(['score','length','start'],ascending=[False,False,True]).iloc[0]
                        if strongest.start!=chosen.start or strongest.end!=chosen.end:
                            bracket(ax,strongest.start,strongest.end,1.11+k*.14,c)
            if i==0: ax.axhline(entropy_threshold,color='#82949c',ls='--',lw=.7)
            ax.set_title(f'{chr(65+2*i+j)}  PRO{ch} · {label}',loc='left',fontweight='bold',pad=57 if i==0 else 8)
            if j==0: ax.set_ylabel('Normalized entropy' if i==0 else 'Entropy difference')
            if i==1: ax.set_xlabel('SDC4 sequence position')
    fig.subplots_adjust(top=.76,bottom=.10,left=.09,right=.98,hspace=.43,wspace=.14)
    figure_legend(fig,legend+DOMAIN_LEGEND+[Line2D([0],[0],color='#82949c',ls='--',label='Diversity threshold')],5)
    finish(fig,out,'dssp_state_diversity')
    # State identity rather than an ambiguous maximum-occupancy line.
    fig,ax=plt.subplots(figsize=(11,3.5)); domain(ax); ax.grid(False)
    for k,(ch,system) in enumerate(( (ch,system) for ch in 'AB' for system in SYSTEMS )):
        y=k+(0.35 if k>=2 else 0)
        ax.broken_barh([(.5,198)],(y-.32,.64),facecolors='#f0f1f2',zorder=1)
        g=div[(div.chain==ch)&(div.system==system)].set_index('seq').reindex(range(1,199))
        for x in g.index[g.dominant_occupancy.isna()]:
            ax.broken_barh([(x-.5,1)],(y-.32,.64),facecolors='#ffffff',edgecolors='#c1cbd0',hatch='//',linewidth=.2,zorder=2)
        rr=ranked[(ranked.chain==ch)&(ranked.system==system)&(ranked.metric=='dominant_occupancy')]
        for r in rr.itertuples():
            ax.broken_barh([(r.start-.5,r.length)],(y-.32,.64),facecolors=STATE_COLORS[r.dominant_state],zorder=3)
            if r.length>=12: ax.text((r.start+r.end)/2,y,f'{r.start}–{r.end}',ha='center',va='center',fontsize=7,color='white' if r.dominant_state=='helix' else '#243443',zorder=4)
    ax.set_yticks([0,1,2.35,3.35],['PROA · With','PROA · Without','PROB · With','PROB · Without']); ax.set_ylim(3.9,-.7)
    for site in (39,61,63): ax.axvline(site,color='#657582',ls=':',lw=.8,zorder=5)
    for edge in (149.5,170.5): ax.axvline(edge,color='#657582',ls='--',lw=.7,zorder=5)
    ax.set_xlabel('SDC4 sequence position'); ax.set_title(f'Persistent secondary structure · ≥{100*persistence_threshold:g}% occupancy · ≥{minimum} consecutive residues',loc='left',fontweight='bold',pad=8)
    fig.subplots_adjust(top=.68,bottom=.16,left=.18,right=.98)
    figure_legend(fig,[Patch(facecolor=c,label=st.capitalize()) for st,c in STATE_COLORS.items()]+[Patch(facecolor='#f0f1f2',label='No qualifying stretch'),Patch(facecolor='white',edgecolor='#c1cbd0',hatch='//',label='Missing')]+DOMAIN_LEGEND[:1]+[Line2D([0],[0],color='#657582',ls='--',label='TM boundaries')],4)
    finish(fig,out,'dssp_persistent_states')
    # Six directed population redistributions, relative to WITH glycolipids.
    # Separate tracks permit overlapping complementary pairs without arbitrary assignment.
    pairs=[(gain,loss) for gain in STATES for loss in STATES if gain!=loss]
    fig,axes=plt.subplots(2,1,figsize=(11,5.4),sharex=True)
    for j,ch in enumerate('AB'):
        ax=axes[j]; domain(ax); ax.grid(False)
        for i,(gain,loss) in enumerate(pairs):
            ax.broken_barh([(.5,198)],(i-.30,.60),facecolors='#f0f1f2',zorder=1)
            rr=red[(red.chain==ch)&(red.gain==gain)&(red.loss==loss)]
            for r in rr.itertuples():
                ax.broken_barh([(r.start-.5,r.length)],(i-.30,.60),facecolors=STATE_COLORS[gain],zorder=3)
                ax.text((r.start+r.end)/2,i-.34,f'{r.start}–{r.end}',ha='center',va='bottom',fontsize=7,color='#243443',zorder=4)
        for site in (39,61,63): ax.axvline(site,color='#82949c',ls=':',lw=.8,zorder=5)
        for edge in (149.5,170.5): ax.axvline(edge,color='#657582',ls='--',lw=.7,zorder=5)
        ax.set_yticks(range(6),[f'{loss.capitalize()} ↓  /  {gain.capitalize()} ↑' for gain,loss in pairs]); ax.set_ylim(5.55,-.7)
        ax.set_title(f'{chr(65+j)}  PRO{ch} · Population changes with glycolipids',loc='left',fontweight='bold')
        if not len(red[red.chain==ch]): ax.text(100,2.5,'No qualifying regions',ha='center',va='center',fontsize=10,color='#657582',bbox=dict(facecolor='white',edgecolor='none',alpha=.9))
    axes[-1].set_xlabel('SDC4 sequence position')
    fig.subplots_adjust(top=.82,bottom=.10,left=.19,right=.98,hspace=.33)
    figure_legend(fig,[Patch(facecolor=STATE_COLORS[s],label=f'{s.capitalize()} gain') for s in STATES]+DOMAIN_LEGEND[:1]+[Line2D([0],[0],color='#657582',ls='--',label='TM boundaries')],5)
    fig.text(.5,.91,f'Both complementary pointwise CIs exclude zero; ≥{minimum} consecutive residues',ha='center',fontsize=9)
    finish(fig,out,'dssp_structural_redistribution')
    fig,axes=plt.subplots(2,2,figsize=(9,3.9),sharex=True,layout='constrained')
    for i,system in enumerate(SYSTEMS):
        for j,ch in enumerate('AB'):
            ax=axes[i,j]; g=sys[(sys.system==system)&(sys.chain==ch)].pivot(index='state',columns='seq',values='mean').reindex(index=STATES,columns=range(1,199)); im=ax.imshow(g.to_numpy(float),aspect='auto',vmin=0,vmax=1,cmap=LinearSegmentedColormap.from_list('occupancy',['#f8f9f9','#b4cbd0','#006971']),extent=(.5,198.5,2.5,-.5),interpolation='nearest'); ax.set_yticks(range(3),[s.capitalize() for s in STATES]); ax.axhline(0.5,color='white',lw=.7); ax.axhline(1.5,color='white',lw=.7); ax.axvline(149.5,color='#657582',lw=.9,ls='--'); ax.axvline(170.5,color='#657582',lw=.9,ls='--');
            for site in (39,61,63): ax.axvline(site,color='#778891',lw=.9,ls=':')
            pass
            ax.set_title(f'PRO{ch} · {"With" if i==0 else "Without"} glycolipids',loc='left',fontweight='bold'); ax.set_xlabel('SDC4 sequence position')
    fig.set_layout_engine(None); fig.subplots_adjust(top=.83,bottom=.13,left=.10,right=.87,hspace=.55,wspace=.25); cax=fig.add_axes([.90,.19,.018,.57]); fig.colorbar(im,cax=cax,label='Occupancy'); figure_legend(fig,[DOMAIN_LEGEND[0],Line2D([0],[0],color='#657582',ls='--',label='TM boundaries')],2); finish(fig,out,'dssp_state_heatmap')

def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('source',type=Path); p.add_argument('--out',type=Path,default=Path('aim1_figures')); p.add_argument('--b-offset',type=int,default=270); p.add_argument('--min-region',type=int,default=4); p.add_argument('--top',type=int,default=3); p.add_argument('--entropy-threshold',type=float,default=.5); p.add_argument('--persistence-threshold',type=float,default=.9); a=p.parse_args()
    if a.min_region<4 or a.top<1: p.error('minimum region must be >=4; top must be positive')
    if not (0<a.entropy_threshold<=1 and .5<a.persistence_threshold<=1): p.error('entropy threshold must be in (0,1]; persistence threshold in (0.5,1]')
    rep,sys,comp=[labels(read(a.source,n),a.b_offset) for n in ('replicate_profiles','system_profiles','system_comparisons')]
    rep=rep[rep.system.isin(SYSTEMS)]; sys=sys[sys.system.isin(SYSTEMS)]
    direct=comp[comp.system_1.eq(WITH)&comp.system_2.eq(WITHOUT)].copy(); rev=comp[comp.system_1.eq(WITHOUT)&comp.system_2.eq(WITH)].copy(); rev[DELTA]=-rev[DELTA]; rev[['difference_ci_low','difference_ci_high']]=-rev[['difference_ci_high','difference_ci_low']].to_numpy(); comp=pd.concat([direct,rev],ignore_index=True)
    for d,keys in [(rep,['system','replicate','chain','seq','state']),(sys,['system','chain','seq','state']),(comp,['chain','seq','state'])]:
        if d.empty or d.duplicated(keys).any(): raise ValueError('Missing or duplicate profile identities')
    identity(pd.concat([rep,sys,comp])); div,per_rep=diversity(rep); regions=ci_regions(comp,a.min_region); ranked=rank_regions(div,a.min_region,a.top,a.entropy_threshold,a.persistence_threshold)
    red=redistribution(comp,a.min_region)
    a.out.mkdir(parents=True,exist_ok=True)
    for name,d in [('dssp_state_diversity_values',div),('dssp_replica_state_values',per_rep),('dssp_ci_regions',regions),('dssp_ranked_regions',ranked),('dssp_contrast_values',comp),('dssp_redistribution_regions',red)]: d.to_csv(a.out/f'{name}.csv',index=False)
    plot(rep,sys,comp,div,regions,ranked,red,a.out,a.top,a.min_region,a.entropy_threshold,a.persistence_threshold); print(regions.to_string(index=False)); print(ranked.to_string(index=False)); print(f'Wrote {a.out}')
if __name__=='__main__': main()
