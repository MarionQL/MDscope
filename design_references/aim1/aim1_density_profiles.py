#!/usr/bin/env python3
"""Plot saved MDscope density profiles and topology-derived spatial reference strips.
Run in the MDscope environment; no trajectory analysis or bootstrap is repeated.
"""
import argparse
from contextlib import contextmanager
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator, ScalarFormatter

WITH, WITHOUT = 'synd4_glycolipids', 'synd4_no_glycolipids'
SYSTEMS = (WITH, WITHOUT)
COLORS = ('#006971', '#aa4b26')
TARGETS = [('lipid_headgroups','Phospholipid headgroups'), ('ceramide_headgroups','Ceramide / glycolipid anchors'), ('acyl_tails','Selected acyl-tail atoms'), ('cholesterol','Cholesterol')]
DELTA = 'difference_system2_minus_system1'
LO, HI = 'difference_ci_low', 'difference_ci_high'

@contextmanager
def tables(source):
    if source.is_dir():
        root = source/'statistics' if (source/'statistics').is_dir() else source
        yield lambda name: pd.read_parquet(root/'profiles'/name)
    else:
        with ZipFile(source) as z:
            def read(name):
                suffix = 'statistics/profiles/'+name
                matches = [s for s in z.namelist() if s == suffix or s.endswith('/'+suffix)]
                if len(matches)!=1: raise ValueError(f'Expected one {suffix}; found {len(matches)}')
                with z.open(matches[0]) as f: return pd.read_parquet(f)
            yield read


def select_profiles(absolute, contrast, run):
    out = {}
    for key, title in TARGETS:
        name = f'density_1d__{run}__{key}'
        a = absolute[(absolute.profile==name)&absolute.system.isin(SYSTEMS)].copy()
        direct = contrast[(contrast.profile==name)&(contrast.system_1==WITH)&(contrast.system_2==WITHOUT)]
        reverse = contrast[(contrast.profile==name)&(contrast.system_1==WITHOUT)&(contrast.system_2==WITH)].copy()
        if len(direct) and len(reverse): raise ValueError(f'Duplicate contrast directions: {name}')
        if len(reverse):
            reverse[DELTA] = -reverse[DELTA]
            reverse[LO],reverse[HI] = -reverse[HI].copy(),-reverse[LO].copy()
        d = (direct if len(direct) else reverse).sort_values('position').copy()
        if d.empty or set(a.system)!=set(SYSTEMS): raise ValueError(f'Missing saved profiles: {name}')
        for _,g in a.groupby('system'):
            if g.position.duplicated().any(): raise ValueError(f'Duplicate bins: {name}')
            if not np.array_equal(np.sort(g.position.to_numpy()), d.position.to_numpy()): raise ValueError(f'Grid mismatch: {name}')
        if d.position.duplicated().any(): raise ValueError(f'Duplicate contrasts: {name}')
        levels = pd.concat([a.ci_level,d.ci_level]).dropna().unique()
        if len(levels)!=1 or not 0<float(levels[0])<1: raise ValueError(f'Unknown/mixed confidence level: {name}')
        for frame,low,high in [(a,'mean_ci_low','mean_ci_high'),(d,LO,HI)]:
            if (frame[low]>frame[high]).any(): raise ValueError(f'Inverted CI: {name}')
        out[key]=(title,a,d,float(levels[0]))
    return out


def snapshot(config, run, system, replicate, frame, slab, center_x, max_range):
    import MDAnalysis as mda
    from mdscope.config import load_config, iter_replicates, analysis_runs
    from mdscope.core.lipid_geometry import bilayer_midplane, planar_box
    cfg=load_config(config,check_paths=False)
    runs=[r.spec for r in analysis_runs(cfg,'density_1d') if r.run_id==run]
    if len(runs)!=1: raise ValueError(f'Unknown density run {run}')
    spec=runs[0]
    if spec.get('axis','z')!='z' or not spec.get('membrane_center_selection'): raise ValueError('Requires membrane-relative z run')
    if max_range>float(spec['half_width_A']): raise ValueError('Plot range exceeds configured profile range')
    reps=[r for r in iter_replicates(cfg,config) if r.system==system]
    if replicate is not None: reps=[r for r in reps if r.label==replicate]
    if not reps: raise ValueError(f'No replicate for {system}/{replicate}')
    rep=reps[0]
    # TPR is a topology input, not a reliable source of coordinates or box.
    frame = int(cfg['trajectory'].get('start') or 0) if frame is None else frame
    u=mda.Universe(str(rep.topology),str(rep.trajectory))
    if not -len(u.trajectory) <= frame < len(u.trajectory):
        raise ValueError(f'{system}/{rep.label}: frame {frame} outside trajectory of {len(u.trajectory)} frames')
    ts=u.trajectory[frame]
    frame=int(ts.frame)
    try:
        planar_box(u.dimensions,2)
    except ValueError as exc:
        raise ValueError(f'{system}/{rep.label}: invalid periodic box at trajectory frame {frame}: {u.dimensions}; source={rep.trajectory}') from exc
    dims=np.asarray(u.dimensions[:3],float)
    if not np.allclose(u.dimensions[3:],90): raise ValueError('Snapshot strip currently requires orthorhombic cell')
    ref=u.select_atoms(spec['membrane_center_selection'])
    if len(ref)<4 or len(ref)!=len(ref.residues): raise ValueError('Invalid midplane anchor selection')
    origin=bilayer_midplane(ref.positions[:,2],dims[2])
    def wrap(x,L): return (x+L/2)%L-L/2
    # A fixed-width real-space slab reduces projection crowding; no atom positions invented.
    x0=dims[0]/2 if center_x is None else center_x
    rows=[]; audit=[]
    for key,_ in TARGETS:
        target=spec['selections'][key]
        if target.get('mode','number')!='number': raise ValueError(f'{key}: expected number density')
        ag=u.select_atoms(target['selection'])
        if not len(ag): raise ValueError(f'{system}: empty selection {key}')
        names,counts=np.unique(ag.resnames,return_counts=True)
        audit.extend(dict(system=system,target=key,resname=n,n_atoms=int(v),selection=target['selection']) for n,v in zip(names,counts))
        xyz=ag.positions.astype(float)
        keep=np.abs(wrap(xyz[:,0]-x0,dims[0]))<=slab/2
        z=wrap(xyz[keep,2]-origin,dims[2]); y=wrap(xyz[keep,1]-dims[1]/2,dims[1])
        rows.extend(dict(target=key,z_A=zz,y_A=yy) for zz,yy in zip(z,y))
    points=pd.DataFrame(rows,columns=['target','z_A','y_A'])
    info={'system':system,'replicate':rep.label,'source':str(rep.trajectory),'frame':frame,'time_ps':float(ts.time),'topology':str(rep.topology),'midplane_A':float(origin),'slab_width_A':slab,'slab_center_x_A':float(x0),'box_y_A':float(dims[1]),'box_z_A':float(dims[2]),'bin_width_A':float(spec.get('bin_width_A',1))}
    return points, info, pd.DataFrame(audit)


def style():
    plt.rcParams.update({'font.size':9,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#273d49','text.color':'#142c39','xtick.color':'#273d49','ytick.color':'#273d49','savefig.dpi':260,'svg.fonttype':'none'})


def finish(fig,out,name):
    for ext in ('png','pdf','svg'): fig.savefig(out/f'{name}.{ext}',bbox_inches='tight',facecolor='white',pad_inches=.08)
    plt.close(fig)


def strip(ax, points, info, title, limit):
    colors={'acyl_tails':'#aeb7bd','cholesterol':'#c39156','lipid_headgroups':'#235c89','ceramide_headgroups':'#8a467c'}
    sizes={'acyl_tails':1.3,'cholesterol':2,'lipid_headgroups':9,'ceramide_headgroups':12}
    for key in colors:
        q=points[points.target==key]
        ax.scatter(q.z_A,q.y_A,s=sizes[key],color=colors[key],alpha=.28 if key in ('acyl_tails','cholesterol') else .85,linewidths=0,label=key.replace('_',' '))
    ax.axvline(0,color='#7d939e',lw=.7,ls=':'); ax.set_xlim(-limit,limit)
    ax.set_ylim(-info['box_y_A']/2,info['box_y_A']/2)
    ax.set_yticks([]); ax.spines['left'].set_visible(False)
    ax.set_title(title,loc='left',fontweight='bold',fontsize=9.5)


def profile_plot(ax,a,d,level,contrast=False):
    ax.axvline(0,color='#7d939e',lw=.7,ls=':')
    if contrast:
        x=d.position.to_numpy(float); y=d[DELTA].to_numpy(float); low=d[LO].to_numpy(float); high=d[HI].to_numpy(float)
        ax.axhline(0,color='#7d939e',lw=.7)
        ax.fill_between(x,low,high,color='#9eafb6',alpha=.25,linewidth=0)
        ax.plot(x,y,color='#657582',lw=1.2)
        for mask,color in [(high<0,COLORS[0]),(low>0,COLORS[1])]:
            ax.scatter(x[mask],y[mask],s=9,color=color,zorder=3)
    else:
        for system,color in zip(SYSTEMS,COLORS):
            q=a[a.system==system].sort_values('position'); x=q.position.to_numpy(float)
            ax.plot(x,q['mean'].to_numpy(float),color=color,lw=1.4,label='With' if system==WITH else 'Without')
            ax.fill_between(x,q.mean_ci_low.to_numpy(float),q.mean_ci_high.to_numpy(float),color=color,alpha=.15,linewidth=0)
    ax.yaxis.set_major_locator(MaxNLocator(3)); ax.yaxis.set_major_formatter(ScalarFormatter(useMathText=True)); ax.ticklabel_format(axis='y',style='sci',scilimits=(-2,2)); ax.grid(axis='y',alpha=.2)


def figures(data,snaps,out,limit):
    style(); out.mkdir(parents=True,exist_ok=True)
    for k,(title,a,d,level) in data.items():
        d.assign(profile=k).to_csv(out/f'{k}_contrast.csv',index=False)
    fig,axs=plt.subplots(6,2,figsize=(8.2,10.4),sharex=True,layout='constrained',gridspec_kw={'height_ratios':[1.15,.28,1,1,1,1]})
    for i,(points,info) in enumerate(snaps):
        strip(axs[0,i],points,info,'With glycolipids' if i==0 else 'Without glycolipids',limit)
    handles,labels=axs[0,0].get_legend_handles_labels(); axs[1,0].axis('off'); axs[1,1].axis('off')
    axs[1,0].legend(handles,labels,loc='center left',ncol=2,fontsize=7,frameon=False)
    axs[1,1].text(.5,.5,'Snapshot reference only; not time-averaged',ha='center',va='center',fontsize=8,transform=axs[1,1].transAxes)
    for i,(key,(title,a,d,level)) in enumerate(data.items(),2):
        for j in range(2):
            ax=axs[i,j]; profile_plot(ax,a,d,level,contrast=bool(j)); ax.set_xlim(-limit,limit)
            ax.set_title(f'{chr(65+2*(i-2)+j)}  {title} — '+('difference' if j else 'density'),loc='left',fontweight='bold',fontsize=9)
            ax.set_ylabel('Δ atoms/Å³' if j else 'Atoms/Å³')
            if i==2 and j==0: ax.legend(frameon=False,fontsize=8)
            if i==2 and j==1: ax.text(.98,.95,f'Without − with\n{100*level:g}% pointwise CI',transform=ax.transAxes,ha='right',va='top',fontsize=7.5)
    for ax in axs[-1]: ax.set_xlabel('Distance from phosphate midplane, z (Å)')
    finish(fig,out,'density_profiles_aligned')
    fig,axs=plt.subplots(2,1,figsize=(7.5,4.4),sharex=True,layout='constrained')
    for i,(points,info) in enumerate(snaps): strip(axs[i],points,info,'With glycolipids' if i==0 else 'Without glycolipids',limit)
    axs[-1].set_xlabel('Distance from phosphate midplane, z (Å)'); axs[0].legend(loc='upper center',bbox_to_anchor=(.5,1.28),ncol=4,frameon=False,fontsize=7)
    finish(fig,out,'membrane_snapshot')


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('summary',type=Path); p.add_argument('config',type=Path); p.add_argument('--out',type=Path,default=Path('aim1_density_figures')); p.add_argument('--run',default='membrane_relative'); p.add_argument('--rep-with'); p.add_argument('--rep-without'); p.add_argument('--frame',type=int,help='Trajectory frame index; defaults to configured trajectory start (or 0)'); p.add_argument('--slab-A',type=float,default=30); p.add_argument('--center-x-A',type=float); p.add_argument('--limit-A',type=float,default=40); args=p.parse_args()
    if args.slab_A<=0 or args.limit_A<=0: p.error('positive slab and plot limit required')
    with tables(args.summary) as read: data=select_profiles(read('system_profiles.parquet'),read('system_comparisons.parquet'),args.run)
    snaps=[]; audits=[]; infos=[]
    for system,rep in zip(SYSTEMS,(args.rep_with,args.rep_without)):
        pts,info,audit=snapshot(args.config,args.run,system,rep,args.frame,args.slab_A,args.center_x_A,args.limit_A)
        snaps.append((pts,info)); infos.append(info); audits.append(audit)
    args.out.mkdir(parents=True,exist_ok=True)
    pd.DataFrame(infos).to_csv(args.out/'snapshot_provenance.csv',index=False)
    pd.concat(audits,ignore_index=True).to_csv(args.out/'selection_audit.csv',index=False)
    figures(data,snaps,args.out,args.limit_A)
    print(pd.concat(audits,ignore_index=True).to_string(index=False))
    print(f'Wrote {args.out}')

if __name__=='__main__': main()
