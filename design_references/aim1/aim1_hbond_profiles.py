#!/usr/bin/env python3
"""Aim 1 protein H-bonds: saved-event residue maps, DSSP alignment and atomic CI forest.
Requires numpy, pandas, matplotlib, pyarrow. No trajectory reads or new inference.
Usage: python aim1_hbond_profiles.py results_memb_full_analysis --out aim1_figures/hbonds
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

SYSTEMS=['synd4_glycolipids','synd4_no_glycolipids']
NAMES=['With glycolipids','Without glycolipids']
COLORS=['#006971','#aa4b26']; SCOPES=['intra_PROA','intra_PROB','interchain']
N=198; HS=(39,61,63); TM=(149.5,170.5)
DELTA='difference_system2_minus_system1'
KEY=['donor','hydrogen','acceptor','interaction_class']
PAIR=['scope','i','j']


def parse(labels,offset):
    m=labels.astype(str).str.extract(r'^PRO([AB]):([A-Za-z]+)(\d+):([^:]+)$')
    if m.isna().any().any(): raise ValueError('Unexpected protein atom label: '+str(labels[m.isna().any(axis=1)].head().tolist()))
    m.columns=['chain','resname','resid','atom']; m['seq']=m.resid.astype(int)-offset*m.chain.eq('B')
    if not m.seq.between(1,N).all(): raise ValueError('Sequence out of range; verify --b-offset')
    return m


def read_profiles(root,offset):
    d=pd.read_parquet(root/'project_summary/statistics/profiles/replicate_profiles.parquet')
    d=d[d.profile.eq('dssp_helix_occupancy') & d.system.isin(SYSTEMS)].copy()
    m=d.position_label.str.extract(r'^PRO([AB]):([A-Za-z]+)(\d+)$')
    if d.empty or m.isna().any().any(): raise ValueError('Invalid DSSP residue labels')
    d['chain']=m[0]; d['resname']=m[1]; d['seq']=m[2].astype(int)-offset*d.chain.eq('B')
    if not d.seq.between(1,N).all() or d.duplicated(['system','replicate','chain','seq']).any(): raise ValueError('Invalid DSSP sequence grid')
    ids=d[['chain','seq','resname']].drop_duplicates()
    if ids.duplicated(['chain','seq']).any(): raise ValueError('Inconsistent residue identities')
    a=ids[ids.chain.eq('A')].set_index('seq').resname.sort_index(); b=ids[ids.chain.eq('B')].set_index('seq').resname.sort_index()
    if not a.equals(b) or list(a.index)!=list(range(1,N+1)): raise ValueError('Expected two matching complete 198-residue sequences')
    for _,g in d.groupby(['system','replicate']):
        if len(g)!=2*N: raise ValueError('Incomplete replica DSSP sequence grid')
    return d, a.to_dict()


def aggregate(events,times,offset,sequence):
    times=np.asarray(times,float)
    if len(times)==0 or not np.isfinite(times).all() or np.any(np.diff(times)<=0): raise ValueError('Invalid H-bond frame grid')
    e=events[['time_ps']+KEY].drop_duplicates().copy()
    e=e[e.donor.str.startswith(('PROA:','PROB:'),na=False)&e.acceptor.str.startswith(('PROA:','PROB:'),na=False)].copy()
    if not e.time_ps.isin(times).all(): raise ValueError('H-bond events do not match count time grid')
    d=parse(e.donor,offset); a=parse(e.acceptor,offset)
    for m in (d,a):
        if not m.resname.eq(m.seq.map(sequence)).all(): raise ValueError('H-bond/DSSP residue identities disagree')
    same=d.chain.eq(a.chain)
    e['scope']=np.where(same,'intra_PRO'+d.chain,'interchain')
    if not e.scope.eq(e.interaction_class).all(): raise ValueError('Interaction class disagrees with atom labels')
    # Undirected within a protomer, fixed A->B axes between protomers.
    e['i']=np.where(same,np.minimum(d.seq,a.seq),np.where(d.chain.eq('A'),d.seq,a.seq))
    e['j']=np.where(same,np.maximum(d.seq,a.seq),np.where(d.chain.eq('A'),a.seq,d.seq))
    db=d.atom.eq('N'); ab=a.atom.isin(['O','OXT','OT1','OT2'])
    e['chemistry']=np.select([db&ab,db|ab],['backbone–backbone','backbone–side chain'],default='side chain–side chain')
    e['alpha']=same & db & a.atom.eq('O') & (d.seq-a.seq).eq(4)
    e['donor_seq']=d.seq; e['donor_chain']=d.chain
    grouped=e.groupby(PAIR)
    pairs=grouped.time_ps.nunique().div(len(times)).rename('occupancy').to_frame()
    pairs['mean_bonds']=grouped.size()/len(times)
    # Alpha profile: occupancy of any N(i) -> O(i-4) bond, by donor residue.
    alpha=e[e.alpha].groupby(['donor_chain','donor_seq']).time_ps.nunique()/len(times)
    alpha=alpha.reindex(pd.MultiIndex.from_product([list('AB'),range(1,N+1)],names=['donor_chain','donor_seq']),fill_value=0).rename('occupancy').reset_index()
    alpha.loc[alpha.donor_seq<5,'occupancy']=np.nan
    atomic=e.groupby(KEY+['scope','i','j','chemistry']).time_ps.nunique().div(len(times)).rename('occupancy').reset_index()
    return pairs.reset_index(),alpha,atomic


def load(root,offset):
    d,seq=read_profiles(root,offset); pp=[]; aa=[]; atom=[]; audit=[]
    for system in SYSTEMS:
        reps=sorted(d.loc[d.system.eq(system),'replicate'].unique())
        if len(reps)!=3: raise ValueError(f'Expected three replicas in {system}, found {reps}')
        for rep in reps:
            folder=root/system/rep/'interactions/hydrogen_bonds'
            # count table includes frames with zero detected H-bonds.
            count=pd.read_parquet(folder/'count_timeseries.parquet'); times=count.time_ps.to_numpy(float)
            events=pd.read_parquet(folder/'events.parquet',columns=['time_ps']+KEY)
            if not events.time_ps.isin(times).all(): raise ValueError(f'{folder}: event time outside grid')
            totals=events.drop_duplicates(['time_ps']+KEY).groupby('time_ps').size().reindex(times,fill_value=0).to_numpy()
            if not np.array_equal(totals,count.hydrogen_bond_total_count.to_numpy()): raise ValueError(f'{folder}: count/event mismatch')
            p,a,b=aggregate(events,times,offset,seq)
            for table,dest in [(p,pp),(a,aa),(b,atom)]: dest.append(table.assign(system=system,replicate=rep))
            audit.append(dict(system=system,replicate=rep,n_frames=len(times),atomic_events=len(events),source=str(folder)))
    return d,seq,pd.concat(pp,ignore_index=True),pd.concat(aa,ignore_index=True),pd.concat(atom,ignore_index=True),pd.DataFrame(audit)


def complete_pairs(p,audit):
    identities=p[PAIR].drop_duplicates(); reps=audit[['system','replicate']].drop_duplicates()
    grid=identities.merge(reps,how='cross').merge(p,on=PAIR+['system','replicate'],how='left',validate='one_to_one')
    grid[['occupancy','mean_bonds']]=grid[['occupancy','mean_bonds']].fillna(0)
    return grid


def save(fig,out,name):
    for ext in ('png','pdf','svg'): fig.savefig(out/f'{name}.{ext}',bbox_inches='tight',facecolor='white',dpi=220)
    plt.close(fig)


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'text.color':'#142c39','axes.labelcolor':'#273d49','axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})


def map_figure(summary,out,threshold):
    occ=LinearSegmentedColormap.from_list('occ',['#f5f6f6',COLORS[0]])
    diff=LinearSegmentedColormap.from_list('diff',[COLORS[0],'#f5f6f6',COLORS[1]])
    fig,axes=plt.subplots(3,3,figsize=(10,10),layout='constrained')
    for r,scope in enumerate(SCOPES):
        q=summary[(summary.scope==scope)&summary.retained]
        for c,field in enumerate(['with_mean','without_mean','delta']):
            ax=axes[r,c]; mat=np.zeros((N,N))
            for x in q.itertuples():
                mat[x.j-1,x.i-1]=getattr(x,field)
                if scope!='interchain': mat[x.i-1,x.j-1]=getattr(x,field)
            im=ax.imshow(mat,origin='lower',extent=(.5,N+.5,.5,N+.5),interpolation='nearest',cmap=occ if c<2 else diff,vmin=0 if c<2 else -1,vmax=1)
            if c==0: occim=im
            if c==2: difim=im
            for site in HS: ax.axvline(site,ls=':',lw=.5,color='#899da5'); ax.axhline(site,ls=':',lw=.5,color='#899da5')
            for edge in TM: ax.axvline(edge,ls='--',lw=.6,color='#899da5'); ax.axhline(edge,ls='--',lw=.6,color='#899da5')
            ax.set_title(f'{chr(65+r*3+c)}  '+(['With glycolipids','Without glycolipids','Without − With'][c] if r==0 else ''),loc='left',fontweight='bold')
            ax.set_xticks([50,100,150]); ax.set_yticks([50,100,150]); ax.set_xlabel('PROA position' if r!=1 else 'PROB position')
            if c==0: ax.set_ylabel(['Within PROA\nPROA position','Within PROB\nPROB position','Between protomers\nPROB position'][r])
    fig.colorbar(occim,ax=axes[:,:2].ravel().tolist(),shrink=.55,label='Any-bond occupancy')
    fig.colorbar(difim,ax=axes[:,2].tolist(),shrink=.55,label='Occupancy contrast (descriptive)')
    fig.suptitle(f'Residue-pair hydrogen bonds | ≥{threshold:.0%} in any replica\nDotted: HS attachment sites · dashed: TM boundaries',fontsize=12)
    save(fig,out,'hbond_residue_maps')


def alpha_figure(d,a,out):
    fig,axes=plt.subplots(2,2,figsize=(10,5),sharex=True,sharey=True,layout='constrained')
    for j,ch in enumerate('AB'):
        for i,(data,chaincol,seqcol,val,label) in enumerate([(d,'chain','seq','value','DSSP helix occupancy'),(a,'donor_chain','donor_seq','occupancy','N(i) → O(i−4) occupancy')]):
            ax=axes[i,j]; ax.axvspan(*TM,color='#d9e4ea',alpha=.65)
            for site in HS: ax.axvline(site,ls=':',lw=.7,color='#899da5')
            for system,color in zip(SYSTEMS,COLORS):
                q=data[data.system.eq(system)&data[chaincol].eq(ch)]
                for _,g in q.groupby('replicate'):
                    v=g.set_index(seqcol)[val].reindex(range(1,N+1)); ax.plot(v.index,v,color=color,lw=.6,alpha=.2)
                v=q.groupby(seqcol)[val].mean().reindex(range(1,N+1)); ax.plot(v.index,v,color=color,lw=1.5)
            ax.set_title(f'{chr(65+2*i+j)}  PRO{ch} · '+label,loc='left',fontweight='bold'); ax.set_ylim(-.03,1.03); ax.set_xlim(.5,N+.5); ax.grid(axis='y',alpha=.15)
            if j==0: ax.set_ylabel('Occupancy')
            if i==1: ax.set_xlabel('SDC4 sequence position (donor for H-bonds)')
    fig.legend(handles=[Line2D([],[],color=c,label=l) for c,l in zip(COLORS,NAMES)]+[Line2D([],[],color='#899da5',ls=':',label='HS attachment sites'),Patch(facecolor='#d9e4ea',label='TM')],loc='upper center',bbox_to_anchor=(.5,1.08),ncol=4,frameon=False)
    save(fig,out,'hbond_dssp_aligned')


def atomic_forest(root,atom,out,top,threshold):
    path=root/'project_summary/statistics/interactions/system_interaction_comparisons.parquet'
    if not path.exists(): print('No saved atomic comparisons; skipping CI forest'); return
    q=pd.read_parquet(path); q=q[q.interaction_type.eq('hydrogen_bonds')&q.metric.eq('occupancy')].copy()
    direct=q.system_1.eq(SYSTEMS[0])&q.system_2.eq(SYSTEMS[1]); reverse=q.system_1.eq(SYSTEMS[1])&q.system_2.eq(SYSTEMS[0]); q=q[direct|reverse].copy(); rev=q.system_1.eq(SYSTEMS[1]); q.loc[rev,DELTA]=-q.loc[rev,DELTA]; q.loc[rev,['difference_ci_low','difference_ci_high']]=-q.loc[rev,['difference_ci_high','difference_ci_low']].to_numpy()
    if {'probability_difference_gt_0','probability_difference_lt_0'}.issubset(q.columns):
        q.loc[rev,['probability_difference_gt_0','probability_difference_lt_0']]=q.loc[rev,['probability_difference_lt_0','probability_difference_gt_0']].to_numpy()
    q['system_1']=SYSTEMS[0]; q['system_2']=SYSTEMS[1]
    if q.duplicated('interaction').any(): raise ValueError('Duplicate atomic comparisons')
    a=atom.copy(); a['interaction']=a[KEY].astype(str).agg(' | '.join,axis=1)
    meta=a.groupby('interaction').agg(max_replica_occupancy=('occupancy','max'),scope=('scope','first'),chemistry=('chemistry','first')).reset_index()
    q=q.merge(meta,on='interaction',how='inner',validate='one_to_one'); q=q[q.max_replica_occupancy.ge(threshold)].copy()
    q['ci_excludes_zero']=q.difference_ci_low.gt(0)|q.difference_ci_high.lt(0); q['abs_delta']=q[DELTA].abs(); q.to_csv(out/'hbond_atomic_contrasts.csv',index=False)
    for level,g in q.groupby('ci_level'):
        g=g[np.isfinite(g[[DELTA,'difference_ci_low','difference_ci_high']]).all(axis=1)&g.difference_ci_low.le(g.difference_ci_high)]
        g=g.sort_values(['ci_excludes_zero','abs_delta'],ascending=False).groupby('scope',group_keys=False).head(top)
        if g.empty: continue
        fig,axes=plt.subplots(1,3,figsize=(15,max(3,top*.36+1.5)),sharex=True,layout='constrained')
        for ax,scope in zip(axes,SCOPES):
            h=g[g.scope.eq(scope)].reset_index(drop=True); ax.axvline(0,color='#899da5',lw=.8); ax.set_title(scope,fontweight='bold'); ax.set_xlim(-1.04,1.04)
            for i,r in h.iterrows():
                color=COLORS[0] if r.difference_ci_high<0 else COLORS[1] if r.difference_ci_low>0 else '#899da5'
                ax.hlines(i,r.difference_ci_low,r.difference_ci_high,color=color,lw=1.5); ax.scatter(r[DELTA],i,color=color,s=20)
            ax.set_yticks(range(len(h)),[x.replace(' | ',' / ').rsplit(' / ',1)[0] for x in h.interaction],fontsize=6); ax.invert_yaxis(); ax.set_xlabel('Without − With')
        fig.suptitle(f'Atomic hydrogen-bond occupancy contrasts · {level:.0%} pointwise CI'); save(fig,out,f'hbond_atomic_forest_{level:g}')


def details(atom,audit,out,threshold):
    atom=atom.copy(); atom['interaction']=atom[KEY].astype(str).agg(' | '.join,axis=1)
    cols=pd.MultiIndex.from_frame(audit[['system','replicate']]); occ=atom.pivot(index='interaction',columns=['system','replicate'],values='occupancy').reindex(columns=cols).fillna(0)
    occ=occ.loc[occ.max(axis=1).ge(threshold)]; occ=occ.loc[occ.max(axis=1).sort_values(ascending=False).index]; occ.to_csv(out/'hbond_atomic_occupancies.csv')
    for start in range(0,len(occ),40):
        p=occ.iloc[start:start+40]; fig,ax=plt.subplots(figsize=(8,max(3,len(p)*.22+1.4)),layout='constrained'); im=ax.imshow(p,aspect='auto',vmin=0,vmax=1,cmap='cividis'); ax.set_yticks(range(len(p)),p.index,fontsize=6); ax.set_xticks(range(len(cols)),[('With' if s==SYSTEMS[0] else 'Without')+'\n'+r for s,r in cols]); fig.colorbar(im,ax=ax,label='Atomic bond occupancy'); save(fig,out,f'hbond_atomic_detail_{start//40+1:03d}')


def pair_label(r):
    a,b=('A','B') if r.scope=='interchain' else (r.scope[-1],)*2
    return f'{a}:{r.resname_i}{r.i} – {b}:{r.resname_j}{r.j}'


def compact_figure(grid,summary,audit,out,limit,threshold):
    # Select strong contrasts and persistent pairs independently; retain union.
    groups=[]
    for scope in SCOPES:
        q=summary[(summary.scope==scope)&summary.retained].copy()
        q['abs_delta']=q.delta.abs(); q['peak_mean']=q[['with_mean','without_mean']].max(axis=1)
        q=pd.concat([q.nlargest(limit,'abs_delta'),q.nlargest(limit,'peak_mean')]).drop_duplicates(PAIR)
        groups.append(q.sort_values(['i','j']))
    cols=pd.MultiIndex.from_frame(audit[['system','replicate']])
    fig=plt.figure(figsize=(10,max(5,sum(max(1,len(q)) for q in groups)*.23+2.5)),layout='constrained')
    gs=fig.add_gridspec(3,2,width_ratios=[1.25,1],height_ratios=[max(2,len(q)) for q in groups])
    cmap=LinearSegmentedColormap.from_list('occ',['#f5f6f6','#006971'])
    for k,(scope,q) in enumerate(zip(SCOPES,groups)):
        ax=fig.add_subplot(gs[k,0]); bx=fig.add_subplot(gs[k,1]); n=len(q)
        ax.set_title({'intra_PROA':'Within PROA','intra_PROB':'Within PROB','interchain':'Between protomers'}[scope],loc='left',fontweight='bold')
        if not n:
            ax.text(.5,.5,'No qualifying pairs',ha='center',transform=ax.transAxes); ax.set_axis_off(); bx.set_axis_off(); continue
        ids=pd.MultiIndex.from_frame(q[PAIR]); values=grid.pivot(index=PAIR,columns=['system','replicate'],values='occupancy').reindex(index=ids,columns=cols)
        ax.imshow(values,aspect='auto',vmin=0,vmax=1,cmap=cmap,interpolation='nearest')
        ax.set_yticks(range(n),[pair_label(r) for r in q.itertuples()],fontsize=8)
        ax.set_xticks(range(len(cols)),[('With' if s==SYSTEMS[0] else 'Without')+'\n'+str(r) for s,r in cols],fontsize=7)
        ax.axvline(2.5,color='white',lw=3)
        for row in range(n):
            for col in range(len(cols)):
                v=values.iloc[row,col]; ax.text(col,row,f'{v:.0%}',ha='center',va='center',fontsize=7,color='white' if v>.58 else '#243443')
        bx.barh(range(n),q.delta,color=[COLORS[0] if v<0 else COLORS[1] if v>0 else '#899da5' for v in q.delta],height=.68)
        bx.axvline(0,color='#899da5',lw=.8); bx.set_ylim(n-.5,-.5); bx.set_xlim(-1,1); bx.set_yticks([]); bx.set_xlabel('Without − With (descriptive)'); bx.grid(axis='x',alpha=.15)
    fig.suptitle(f'Residue-pair H-bond occupancy · ≥{threshold:.0%} in any replica\nUnion of top {limit} contrasts and top {limit} persistent pairs per category',fontsize=11)
    save(fig,out,'hbond_compact_pairs')
    pd.concat(groups).to_csv(out/'hbond_compact_selected_pairs.csv',index=False)


def participation(atom,audit):
    rows=[]
    for r in atom.itertuples():
        if r.scope=='interchain': endpoints=[('A',r.i),('B',r.j)]; category='Interprotomer'
        else:
            endpoints=list(dict.fromkeys([(r.scope[-1],r.i),(r.scope[-1],r.j)]))
            category='Backbone' if r.chemistry=='backbone–backbone' else 'Side-chain involved'
        for chain,seq in endpoints: rows.append((r.system,r.replicate,chain,seq,category,r.occupancy))
    keys=['system','replicate','chain','seq','category']
    df=pd.DataFrame(rows,columns=keys+['mean_bonds'])
    full=audit[['system','replicate']].merge(pd.DataFrame([(c,i,k) for c in 'AB' for i in range(1,N+1) for k in ['Backbone','Side-chain involved','Interprotomer']],columns=keys[2:]),how='cross')
    return full.merge(df.groupby(keys).mean_bonds.sum().reset_index(),on=keys,how='left').fillna({'mean_bonds':0})


def participation_figure(p,out):
    fig,axes=plt.subplots(3,2,figsize=(11,7),sharex=True,layout='constrained')
    for i,category in enumerate(['Backbone','Side-chain involved','Interprotomer']):
        top=max(.1,p[p.category.eq(category)].mean_bonds.max()*1.08)
        for j,ch in enumerate('AB'):
            ax=axes[i,j]; ax.axvspan(*TM,color='#d9e4ea',alpha=.65)
            for site in HS: ax.axvline(site,color='#899da5',ls=':',lw=.8)
            for k,(system,color) in enumerate(zip(SYSTEMS,COLORS)):
                q=p[p.category.eq(category)&p.chain.eq(ch)&p.system.eq(system)]
                v=q.groupby('seq').mean_bonds.mean(); ax.bar(v.index+(-.2 if k==0 else .2),v,width=.38,color=color)
            ax.set_ylim(0,top); ax.set_xlim(.5,N+.5); ax.grid(axis='y',alpha=.15); ax.set_title(f'{chr(65+i*2+j)}  PRO{ch} · {category}',loc='left',fontweight='bold')
            if j==0: ax.set_ylabel('Mean bonds / frame')
            if i==2: ax.set_xlabel('SDC4 sequence position')
    fig.legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(COLORS,NAMES)]+[Line2D([],[],color='#899da5',ls=':',label='HS attachment sites'),Patch(facecolor='#d9e4ea',label='TM')],loc='upper center',bbox_to_anchor=(.5,1.04),ncol=4,frameon=False)
    save(fig,out,'hbond_sequence_participation')


def arcs_figure(summary,atom,out,threshold,limit,delta_cut):
    from matplotlib.path import Path as MPath
    from matplotlib.patches import PathPatch
    fig,axes=plt.subplots(3,1,figsize=(12,7.5),layout='constrained')
    records=[]
    for ax,scope in zip(axes,SCOPES):
        q=summary[(summary.scope==scope)&summary.retained].copy(); q['peak']=q[['with_mean','without_mean']].max(axis=1); q['abs_delta']=q.delta.abs()
        # Retain strong differences and persistent connections, not only one ranking.
        q=pd.concat([q.nlargest(limit,'abs_delta'),q.nlargest(limit,'peak')]).drop_duplicates(PAIR)
        records.append(q)
        ax.axvspan(*TM,color='#d9e4ea',alpha=.55)
        for site in HS: ax.axvline(site,color='#899da5',ls=':',lw=.7)
        inter=scope=='interchain'
        ax.axhline(0,color='#243443',lw=.9)
        if inter: ax.axhline(1,color='#243443',lw=.9)
        for r in q.sort_values('abs_delta').itertuples():
            color=COLORS[0] if r.delta < -delta_cut else COLORS[1] if r.delta > delta_cut else '#899da5'
            lw=.55+2.3*r.peak
            if inter: verts=[(r.i,1),(r.i,.5),(r.j,.5),(r.j,0)]
            else:
                height=.12+.85*np.sqrt(abs(r.j-r.i)/N)
                # Local sequence connections above; long range below.
                height*=1 if abs(r.j-r.i)<=5 else -1
                verts=[(r.i,0),(r.i,height),(r.j,height),(r.j,0)]
            ax.add_patch(PathPatch(MPath(verts,[MPath.MOVETO]+[MPath.CURVE4]*3),facecolor='none',edgecolor=color,lw=lw,alpha=.78))
        ax.set_xlim(.5,N+.5); ax.set_ylim(-.85,1.15 if inter else .85); ax.set_yticks([0,1],['PROB','PROA']) if inter else ax.set_yticks([])
        ax.set_title({'intra_PROA':'A  PROA · local (above) / long-range (below)','intra_PROB':'B  PROB · local (above) / long-range (below)','interchain':'C  Interprotomer connections'}[scope],loc='left',fontweight='bold'); ax.set_xlabel('SDC4 sequence position')
    fig.legend(handles=[Line2D([],[],color=c,lw=2,label=l) for c,l in zip(COLORS+['#899da5'],['Higher with','Higher without',f'|difference| ≤ {delta_cut:.0%}'])]+[Line2D([],[],color='#899da5',ls=':',label='HS attachment sites'),Patch(facecolor='#d9e4ea',label='TM')],loc='upper center',bbox_to_anchor=(.5,1.04),ncol=5,frameon=False)
    fig.suptitle('H-bond connectivity · line width = larger condition mean occupancy\nColors show descriptive contrasts, not CI support',fontsize=10)
    save(fig,out,'hbond_connectivity_arcs'); pd.concat(records).to_csv(out/'hbond_arc_selected_pairs.csv',index=False)


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('root',type=Path,help='MDscope output root containing system replica directories and project_summary'); p.add_argument('--out',type=Path,default=Path('aim1_figures/hbonds')); p.add_argument('--b-offset',type=int,default=270); p.add_argument('--min-occupancy',type=float,default=.2); p.add_argument('--top',type=int,default=8); p.add_argument('--details',action='store_true'); p.add_argument('--pair-top',type=int,default=12); p.add_argument('--arc-top',type=int,default=25); p.add_argument('--arc-delta',type=float,default=.10); p.add_argument('--matrix',action='store_true'); args=p.parse_args()
    if not 0<=args.min_occupancy<=1 or min(args.top,args.pair_top,args.arc_top)<1 or not 0<=args.arc_delta<=1: p.error('Invalid threshold or top count')
    root=args.root.parent if args.root.name=='project_summary' else args.root
    d,seq,pairs,a,atom,audit=load(root,args.b_offset); grid=complete_pairs(pairs,audit); args.out.mkdir(parents=True,exist_ok=True); style()
    summary=grid.groupby(PAIR+['system']).occupancy.mean().unstack('system').reindex(columns=SYSTEMS).rename(columns=dict(zip(SYSTEMS,['with_mean','without_mean']))).reset_index(); summary['delta']=summary.without_mean-summary.with_mean
    summary=summary.merge(grid.groupby(PAIR).occupancy.max().rename('max_replica_occupancy').reset_index(),on=PAIR); summary['retained']=summary.max_replica_occupancy.ge(args.min_occupancy); summary['resname_i']=summary.i.map(seq); summary['resname_j']=summary.j.map(seq)
    for name,table in [('hbond_pair_replica_values',grid),('hbond_pair_condition_values',summary),('hbond_alpha_replica_values',a),('hbond_atomic_replica_values',atom),('hbond_input_audit',audit)]: table.to_csv(args.out/f'{name}.csv',index=False)
    chemistry=atom.groupby(['system','replicate','scope','chemistry']).occupancy.sum().rename('mean_atomic_bonds_per_frame').reset_index()
    chemistry.to_csv(args.out/'hbond_chemistry_observed.csv',index=False)
    compact_figure(grid,summary,audit,args.out,args.pair_top,args.min_occupancy)
    part=participation(atom,audit); part.to_csv(args.out/'hbond_sequence_participation.csv',index=False); participation_figure(part,args.out)
    arcs_figure(summary,atom,args.out,args.min_occupancy,args.arc_top,args.arc_delta)
    if args.matrix: map_figure(summary,args.out,args.min_occupancy)
    alpha_figure(d,a,args.out); atomic_forest(root,atom,args.out,args.top,args.min_occupancy)
    if args.details: details(atom,audit,args.out,args.min_occupancy)
    print(f'Wrote {args.out}; pair contrasts are descriptive, atomic forest uses saved pointwise CIs.')

if __name__=='__main__': main()
