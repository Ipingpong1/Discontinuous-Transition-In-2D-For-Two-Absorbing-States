"""Incremental analysis of completed runs only; never refits frozen predictions."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import numpy as np
from common import atomic_json


def interval(values):
    x=np.asarray(values,float)
    if len(x)<2:
        return dict(n=len(x),mean=float(x.mean()) if len(x) else None,ci95=None)
    rng=np.random.default_rng(20261124)
    boot=np.array([rng.choice(x,len(x),replace=True).mean() for _ in range(1000)])
    return dict(n=len(x),mean=float(x.mean()),ci95=np.quantile(boot,[.025,.975]).tolist())


def parent_summary(rows,key,value):
    grouped=defaultdict(lambda:defaultdict(list))
    for row in rows:
        grouped[tuple(row[k] for k in key)][row['parent']].append(row[value])
    return [dict(zip(key,k),**interval([np.mean(v) for v in p.values()])) for k,p in sorted(grouped.items())]


def front_widths(density,L,axis,times,control=None):
    """Equimolar width using the paired bulk control where available.

    A growing absorbing band eventually invades the local reference region.
    That makes a local-only estimate spuriously plateau at 3L/4. Keep that
    estimate as a diagnostic and restrict fits to an earlier safe window.
    """
    n=density.shape[1]
    yy,xx=np.meshgrid((np.arange(n)+.5)*L/n,(np.arange(n)+.5)*L/n,indexing='ij')
    coordinate=xx if axis==1 else yy
    far=(coordinate<L/8)|(coordinate>7*L/8)
    local=density[:,far].mean(axis=1)
    reference=np.interp(times,control[0],control[1]) if control is not None else local
    widths=np.full(len(times),np.nan)
    valid=reference>.005
    widths[valid]=L*(1-density[valid].mean(axis=(1,2))/reference[valid])
    return widths,reference,local


def front_fitting_mask(widths,times,L):
    # A noisy width can cross the safe boundary and later re-enter. Selecting
    # those later points conditions the slope on the fluctuations themselves.
    # Stop at the first exit, including exits before the late-time fit begins.
    widths=np.asarray(widths);times=np.asarray(times)
    safe=np.isfinite(widths)&(widths>L/8)&(widths<5*L/8)
    exits=np.flatnonzero(~safe)
    if len(exits):safe[exits[0]:]=False
    return safe&(times>=times[-1]*.25)


def droplet_fitting_mask(radii,times,xi,window):
    """A radius that leaves its resolved window cannot re-enter the fit."""
    radii=np.asarray(radii);times=np.asarray(times)
    safe=np.isfinite(radii)&(radii>2*xi)&(radii<window-2*xi)
    exits=np.flatnonzero(~safe)
    if len(exits):safe[exits[0]:]=False
    return safe&(times>=times[-1]*.15)


def reference_screen(series):
    """A descriptive late-time stability screen, not a stationarity test.

    Compare the last two time quarters rather than counts of recorded points;
    this also works with logarithmically sampled output. A changing background
    cannot supply a stationary active-phase density for a coexistence fit.
    """
    times=series[:,0];rho=series[:,2];end=times[-1]
    previous=rho[(times>=.5*end)&(times<.75*end)]
    final=rho[times>=.75*end]
    if not len(previous) or not len(final):
        return dict(eligible=False,reason='insufficient late-time samples')
    before=float(previous.mean());after=float(final.mean())
    change=(after-before)/before if before>0 else None
    resolved=after>.005
    steady=change is not None and abs(change)<=.10
    return dict(eligible=bool(resolved and steady),previous_quarter_mean=before,
                final_quarter_mean=after,relative_change=change,
                reason='passes descriptive screen' if resolved and steady else
                       'reference density unresolved' if not resolved else 'reference still changing',
                density_cutoff=.005,relative_change_cutoff=.10)


def extinction_bracket(series,r):
    """Exact absorption in an active-seed run; output cadence bounds the time."""
    zero=np.flatnonzero(series[:,2]==0)
    if not len(zero):return None
    k=int(zero[0])
    return [float(series[max(0,k-1),0]*r),float(series[k,0]*r)]


def screened_front_groups(rows,planned):
    """Do not choose only those parent realizations with stable controls."""
    keys=('r','refresh','q','L')
    expected=defaultdict(set)
    for task in planned:
        if task['kind']=='evolve' and task['geometry']=='front':
            expected[tuple(task[k] for k in keys)].add(task['id'])
    available={x['id']:x for x in rows if x['geometry']=='front'}
    reports=[];eligible=[]
    for key,ids in sorted(expected.items()):
        group=[available[name] for name in sorted(ids) if name in available]
        passing=[x for x in group if x.get('front_speed_eligible',False)]
        steady=[x for x in group if x.get('reference_screen',{}).get('eligible',False)]
        accept=len(passing)==len(ids)
        reports.append(dict(zip(keys,key),expected=len(ids),completed=len(group),
                            passing=len(passing),reference_passing=len(steady),
                            all_references_steady=len(steady)==len(ids),eligible=accept))
        if accept:eligible.extend(group)
    return reports,eligible


def coarse_spin_stats(ones,block,sizes):
    """Distinguish local ordering, global bias, and spatial inhomogeneity."""
    m=2*ones.astype(np.float64)/block**2-1
    L=m.shape[-1]*block;global_m=m.mean(axis=(1,2))
    moments={};connected={}
    for size in sorted(set(sizes)):
        if size<block or L%size or size%block:continue
        n=L//size;scale=size//block
        mb=m.reshape(len(m),n,scale,n,scale).mean(axis=(2,4))
        moments[str(size)]=np.mean(mb**2,axis=(1,2)).tolist()
        connected[str(size)]=np.var(mb,axis=(1,2)).tolist()
    return dict(global_m=global_m.tolist(),block_m2=moments,block_spatial_variance=connected)


def growth_background_screen(rows,parents,r,refresh,q,L):
    controls=[x for x in rows if x['kind']=='evolve' and x['geometry']=='bulk' and
              (x['r'],x['refresh'],x['q'],x['L'])==(r,refresh,q,L) and x['parent'] in parents]
    available={x['parent'] for x in controls}
    passing={x['parent'] for x in controls if x.get('reference_screen',{}).get('eligible',False)}
    eligible=bool(parents and available==parents and passing==parents and
                  all(x.get('reference_screen',{}).get('eligible',False) for x in controls))
    return dict(expected=len(parents),available=len(available),passing=len(passing),eligible=eligible)


def droplet_group_completion(rows,planned,r,refresh,q,L):
    """Do not promote a curvature fit from whichever radii finished first."""
    expected={t['id'] for t in planned if t['kind']=='evolve' and t['geometry']=='drop' and
              (t['r'],t['refresh'],t['q'],t['L'])==(r,refresh,q,L)}
    available={x['id'] for x in rows if x['kind']=='evolve' and x['geometry']=='drop' and
               (x['r'],x['refresh'],x['q'],x['L'])==(r,refresh,q,L)}
    return dict(expected=len(expected),completed=len(expected&available),
                complete=bool(expected and expected<=available),missing=sorted(expected-available))


def droplet_window_fates(rows,planned):
    """Keep unresolved/escaped radii in each planned absorbing-seed group."""
    keys=('r','refresh','q','L')
    expected=defaultdict(set)
    for task in planned:
        if task['kind']=='evolve' and task['geometry']=='drop':
            expected[tuple(task[k] for k in keys)+(task['R'],)].add(task['id'])
    available={row['id']:row for row in rows if row['geometry']=='drop'}
    reports=[]
    for key,ids in sorted(expected.items()):
        group=[available[name] for name in sorted(ids) if name in available]
        reasons=defaultdict(int)
        for row in group:
            reasons[row.get('radius_first_exit',{}).get('reason','no observed exit')]+=1
        resolved=[row for row in group if row.get('R_initial') is not None and row.get('R_end') is not None]
        reports.append(dict(zip(keys+('R0',),key),expected=len(ids),completed=len(group),
            complete=len(group)==len(ids),window_exit_counts=dict(reasons),
            no_resolved_late_slope=sum('radial_speed' not in row for row in group),
            defined_endpoint_comparisons=len(resolved),
            larger_final_radius=sum(row['R_end']>row['R_initial'] for row in resolved),
            smaller_final_radius=sum(row['R_end']<row['R_initial'] for row in resolved),
            passing_backgrounds=sum(row['reference_screen']['eligible'] for row in group),
            note='Equimolar-radius diagnostics retain every completed seed. A resolution exit is not exact extinction; endpoint changes after a window exit and coarsening backgrounds need separate interpretation.'))
    return reports


def micro_analysis(tasks,root):
    rows=[];prediction=[];freeze_path=root/'out/freeze_closure/freeze.json'
    frozen=json.loads(freeze_path.read_text()) if freeze_path.exists() else None
    if frozen:
        model=root/'out/freeze_closure/model.npz'
        assert hashlib.sha256(model.read_bytes()).hexdigest()==frozen['model_sha256'], 'Frozen model changed'
    for task in tasks:
        if task['kind']!='micro':continue
        folder=root/'out'/task['id']
        with np.load(folder/'micro.npz') as d:
            m0,a0=d['global_initial'];obs=d['global_values'];r=task['r']
            expected=d['exact_global']
            events=d['events'].mean(axis=0)
            row=dict(id=task['id'],parent=task['parent_id'],geometry=task['geometry'],q=task['q'],r=r,refresh=task['refresh'],
                     dm_one=float((obs[:,0,0].mean()-m0)/r),da_one=float((obs[:,0,1].mean()-a0)/r),
                     dm_parallel_exact=float(expected[0]),da_parallel_exact=float(expected[1]),
                     dm_one_variance_rate=float(obs[:,0,0].var(ddof=1)/r),
                     dm_parallel_exact_variance_rate=float(expected[2]),
                     creation_rate=float(events[0]/r),destruction_rate=float(events[1]/r),
                     double_like_rate=float(events[2]/r),double_unlike_rate=float(events[3]/r),
                     pair_signed=float(d['pair_term'].sum()),
                     da_residual=float((obs[:,0,1].mean()-a0)/r-expected[1]))
            # Exact identities apply to parallel updates only. Fresh schedules
            # intentionally change the within-sweep causal history.
            rows.append(row)
            if task['role']=='holdout':
                if not frozen or task['id'] not in frozen['heldout_predictions']:
                    raise RuntimeError('Holdout results without frozen predictions')
                path=folder/'prediction.npz'
                assert hashlib.sha256(path.read_bytes()).hexdigest()==frozen['heldout_predictions'][task['id']]
                with np.load(path) as pred:
                    for b in (64,128):
                        for lag in (2,8,32):
                            k=int(np.argmin(abs(d['tau']-lag)));tau=float(d['tau'][k])
                            for response,idx in (('m_one',0),('m_two',0),('a_two',1),('var_m',0),('var_a',2)):
                                actual=d[f'cov_{b}'][k,idx]/tau if response.startswith('var') else d[f'delta_{b}'][k,idx]/tau
                                guess=pred[f'b{b}_lag{lag}_{response}']
                                record=dict(id=task['id'],parent=task['parent_id'],r=r,refresh=task['refresh'],
                                    block=b,lag=lag,response=response,mse=float(np.mean((guess-actual)**2)),
                                    zero_mse=float(np.mean(actual**2)),bias=float(np.mean(guess-actual)),clones=int(d['clones']))
                                if not response.startswith('var'):
                                    variance_index=2 if response=='a_two' else 0
                                    floor=float(np.mean(d[f'cov_{b}'][k,variance_index])/(int(d['clones'])*tau**2))
                                    initial=d[f'initial_{b}'][1 if response=='a_two' else 0]
                                    final=initial+guess*tau
                                    lower=0 if response=='a_two' else -1
                                    record.update(sampling_noise_mse=floor,excess_mse=record['mse']-floor,
                                                  bound_violation_fraction=float(np.mean((final<lower-1e-6)|(final>1+1e-6))))
                                if response.startswith('var'):
                                    active=d[f'initial_{b}'][1]>.002
                                    if active.any():
                                        ratio=np.log(np.maximum(guess[active],1e-14)/np.maximum(actual[active],1e-14))
                                        record['log_mse']=float(np.mean(ratio**2))
                                        record['log_bias']=float(np.mean(ratio))
                                prediction.append(record)
    return dict(runs=rows,identity_residual=parent_summary([x for x in rows if x['refresh']==0],
                  ['geometry','r','q'],'da_residual'),
                predictions=parent_summary(prediction,['r','refresh','block','lag','response'],'mse'),
                prediction_rows=prediction)


def macro_analysis(tasks,root,planned=None):
    curves=[];rows=[];bulk_curves=[]
    lookup={(t.get('parent'),t['q']):t for t in tasks if t['kind']=='evolve' and t['geometry']=='bulk'}
    for task in tasks:
        if task['kind'] not in ('parent','evolve'):continue
        folder=root/'out'/task['id']
        series=np.atleast_2d(np.loadtxt(folder/'series.txt'))
        row=dict(id=task['id'],kind=task['kind'],geometry=task['geometry'],r=task['r'],refresh=task['refresh'],
                 q=task['q'],L=task['L'],parent=task.get('parent_id',0),tau_end=float(series[-1,0]*task['r']),
                 rho_initial=float(series[0,2]),rho_final=float(series[-1,2]),
                 rho_tail=float(series[len(series)//2:,2].mean()))
        if task['kind']=='parent' or task['geometry']=='bulk':
            if task['kind']!='parent':
                row['reference_screen']=reference_screen(series)
                with np.load(folder/'states.blk.npz') as maps:
                    b=int(maps['block']);L=task['L']
                    spatial=coarse_spin_stats(maps['ones'],b,(128,256,512,1024,L//8))
                    bulk_curves.append(dict(id=task['id'],tau=(maps['t']*task['r']).tolist(),**spatial))
                row['global_m_final']=spatial['global_m'][-1]
                row['block_m2_final']={k:v[-1] for k,v in spatial['block_m2'].items()}
                row['block_spatial_variance_final']={k:v[-1] for k,v in spatial['block_spatial_variance'].items()}
            rows.append(row);continue
        d=np.load(folder/'states.blk.npz');b=int(d['block']);L=task['L']
        density=d['bond'].astype(float)/(2*b*b);times=d['t']*task['r']
        n=L//b;yy,xx=np.meshgrid((np.arange(n)+.5)*b,(np.arange(n)+.5)*b,indexing='ij')
        distance=np.hypot(xx-L/2,yy-L/2)
        xi={1:52,.9:80,.75:110,.5:216,.25:350}.get(task['r'],200)
        values=[];bulk=[];censored=False
        if task['geometry']=='front':
            axis=1 if (task.get('parent_id',0)//2)%2 else 0
            control_task=lookup.get((task['parent'],task['q']))
            control=None
            if control_task:
                cs=np.loadtxt(root/'out'/control_task['id']/'series.txt')
                control=(cs[:,0]*task['r'],cs[:,2])
                row['reference_screen']=reference_screen(cs)
            else:
                row['reference_screen']=dict(eligible=False,reason='paired bulk control not complete')
            values,reference,local=front_widths(density,L,axis,times,control)
            bulk=reference.tolist()
            row['front_reference']='paired_bulk_control' if control is not None else 'local_far_field'
            row['local_far_field_tail']=float(np.mean(local[len(local)//2:]))
            row['initial_band_width']=float(values[0]) if np.isfinite(values[0]) else None
            tail=values[times>=.75*times[-1]]
            row['late_band_width']=float(np.nanmean(tail)) if np.isfinite(tail).any() else None
            # Preserve a fast invasion even if it exits the fitting window
            # before the late-time velocity estimate can be made.
            resolved=np.isfinite(values)&(values>L/16)&(values<15*L/16)
            exits=np.flatnonzero((times>0)&(~resolved))
            if len(exits):
                k=int(exits[0])
                row['band_first_exit']=dict(time_bracket=[float(times[k-1]),float(times[k])],
                    reason='reference unresolved' if not np.isfinite(values[k]) else
                           'band narrower than L/16' if values[k]<=L/16 else 'band wider than 15L/16')
            valid=front_fitting_mask(values,times,L)
            pointwise=np.isfinite(values)&(values>L/8)&(values<5*L/8)&(times>=times[-1]*.25)
            row['front_window_policy']='contiguous prefix before first safe-width exit'
            row['front_reentry_points_excluded']=int(np.count_nonzero(pointwise&~valid))
            if valid.sum()>=8:
                row['front_speed']=float(np.polyfit(times[valid],values[valid],1)[0]/2)
                row['front_fit_points']=int(valid.sum())
            row['front_speed_eligible']=bool('front_speed' in row and row['reference_screen']['eligible'])
            censored=not valid[-1]
        else:
            R0=task['R'];window=min(L/3,max(1.8*R0,R0+6*xi))
            far=distance>window+min(3*xi,L/12)
            region=distance<window
            control=lookup.get((task['parent'],task['q']))
            if control:
                cs=np.loadtxt(root/'out'/control['id']/'series.txt')
            else:cs=None
            row['reference_screen']=reference_screen(cs) if cs is not None else dict(eligible=False,reason='paired bulk control not complete')
            for k,rho in enumerate(density):
                if task['geometry']=='active_drop':
                    rb=float(np.interp(times[k],cs[:,0]*task['r'],cs[:,2])) if cs is not None else np.nan
                    deficit=rho/rb if rb>.005 else rho*np.nan
                else:
                    rb=float(rho[far].mean());deficit=1-rho/rb if rb>.005 else rho*np.nan
                bulk.append(rb)
                area=float(deficit[region].sum()*b*b)
                values.append(np.sqrt(max(0,area)/np.pi) if np.isfinite(area) else np.nan)
            values=np.array(values)
            valid=droplet_fitting_mask(values,times,xi,window)
            safe=np.isfinite(values)&(values>2*xi)&(values<window-2*xi)
            exits=np.flatnonzero(~safe)
            if len(exits):
                k=int(exits[0])
                row['radius_first_exit']=dict(time_bracket=[float(times[max(0,k-1)]),float(times[k])],
                    reason='reference unresolved' if not np.isfinite(values[k]) else
                           'radius below resolution' if values[k]<=2*xi else 'radius exceeds fitting window')
            pointwise=safe&(times>=times[-1]*.15)
            row['radius_window_policy']='contiguous prefix before first resolved-radius exit'
            row['radius_reentry_points_excluded']=int(np.count_nonzero(pointwise&~valid))
            if valid.sum()>=8:
                row['R_mean']=float(values[valid].mean())
                row['area_speed_2pi']=float(np.polyfit(times[valid],values[valid]**2/2,1)[0])
                row['radial_speed']=float(np.polyfit(times[valid],values[valid],1)[0])
            row['R0']=R0;row['R_initial']=float(values[0]) if np.isfinite(values[0]) else None
            row['R_end']=float(values[-1]) if np.isfinite(values[-1]) else None
            row['radius_window']=window
            if task['geometry']=='active_drop':
                row['extinction_time_bracket']=extinction_bracket(series,task['r'])
                row['exactly_absorbed']=row['extinction_time_bracket'] is not None
                if cs is not None:
                    row['reference_screen']=reference_screen(cs)
                    ref=np.interp(series[:,0]*task['r'],cs[:,0]*task['r'],cs[:,2])
                    whole=np.full(len(series),np.nan)
                    good=ref>.005
                    whole[good]=L*np.sqrt(series[good,2]/ref[good]/np.pi)
                    # This uses all activity, so it does not lose a translating,
                    # elongated or expanding seed outside the fixed fitting disc.
                    row['R_whole_initial']=float(whole[0]) if np.isfinite(whole[0]) else None
                    row['R_whole_final']=float(whole[-1]) if np.isfinite(whole[-1]) else None
            censored=not valid[-1]
        row['censored']=bool(censored)
        row['bulk_tail']=float(np.nanmean(bulk[len(bulk)//2:])) if np.isfinite(bulk).any() else None
        curves.append(dict(id=task['id'],tau=times.tolist(),value=[float(v) if np.isfinite(v) else None for v in values],
                           bulk=[float(v) if np.isfinite(v) else None for v in bulk]))
        rows.append(row)
    fronts=[x for x in rows if 'front_speed' in x]
    screen_groups,eligible_fronts=screened_front_groups(rows,planned if planned is not None else tasks)
    seeds=defaultdict(list)
    for x in rows:
        if x['geometry']=='active_drop':seeds[(x['r'],x['refresh'],x['q'],x['L'],x['R0'])].append(x)
    fates=[]
    for (r,refresh,q,L,R),v in sorted(seeds.items()):
        size_known=[x for x in v if x.get('R_whole_final') is not None and x.get('R_whole_initial') is not None]
        fates.append(dict(r=r,refresh=refresh,q=q,L=L,R0=R,n=len(v),
                          extinct=sum(x['exactly_absorbed'] for x in v),
                          radius_comparisons=len(size_known),
                          larger_final_than_initial=sum(x['R_whole_final']>x['R_whole_initial'] for x in size_known)))
    drops=[x for x in rows if x['geometry']=='drop' and 'area_speed_2pi' in x]
    fits=[]
    groups=defaultdict(list)
    for x in drops:groups[(x['r'],x['refresh'],x['q'],x['L'])].append(x)
    for (r,refresh,q,L),v in sorted(groups.items()):
        if len(v)<8 or len({x['R0'] for x in v})<3:continue
        X=np.array([[x['R_mean'],-1] for x in v]);y=np.array([x['area_speed_2pi'] for x in v])
        coef=np.linalg.lstsq(X,y,rcond=None)[0]
        rng=np.random.default_rng(1234);parents=sorted({x['parent'] for x in v});boot=[]
        for _ in range(500):
            ids=[i for p in rng.choice(parents,len(parents),replace=True) for i,x in enumerate(v) if x['parent']==p]
            if np.linalg.matrix_rank(X[ids])==2:boot.append(np.linalg.lstsq(X[ids],y[ids],rcond=None)[0])
        expected={t['parent_id'] for t in (planned if planned is not None else tasks)
                  if t['kind']=='evolve' and t['geometry']=='drop' and (t['r'],t['refresh'],t['q'],t['L'])==(r,refresh,q,L)}
        background=growth_background_screen(rows,expected,r,refresh,q,L)
        completion=droplet_group_completion(rows,planned if planned is not None else tasks,r,refresh,q,L)
        fits.append(dict(r=r,refresh=refresh,q=q,L=L,n=len(v),a=float(coef[0]),K=float(coef[1]),
                         ci95=np.quantile(boot,[.025,.975],axis=0).tolist(),
                         background_screen=background,completion=completion,
                         eligible=bool(background['eligible'] and completion['complete']),
                         warning='Conditional growth-law diagnostic; inspect lost droplets and background controls before interpreting coexistence.'))
    return dict(runs=rows,fronts=parent_summary(fronts,['r','refresh','q','L'],'front_speed'),
                eligible_fronts=parent_summary(eligible_fronts,['r','refresh','q','L'],'front_speed'),
                front_screen_groups=screen_groups,
                active_seed_fates=fates,
                absorbing_seed_window_fates=droplet_window_fates(rows,planned if planned is not None else tasks),
                growth_fits=fits,
                eligible_growth_fits=[x for x in fits if x['eligible']],
                curves=curves,bulk_curves=bulk_curves,
                reference_screen_note='A <=10% change between the last two quarters and density >0.005 is only a descriptive screen. Every planned front and paired control in a parameter group must pass; stable parent realizations are not selected in isolation. Passing does not establish stationarity, coexistence or transition order; failing excludes the group from boundary calibration.')


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    a=ap.parse_args();root=a.root
    all_tasks=[json.loads(x) for x in (root/'manifest.jsonl').read_text().splitlines()]
    completed=[t for t in all_tasks if (root/'done'/f"{t['id']}.json").exists()]
    result=dict(total=len(all_tasks),completed=len(completed),failed=len(list((root/'failed').glob('*.json'))),
                micro=micro_analysis(completed,root),macro=macro_analysis(completed,root,all_tasks))
    out=root/'analysis';out.mkdir(exist_ok=True)
    atomic_json(out/'results.json',result)
    print(json.dumps({k:result[k] for k in ('total','completed','failed')}))


if __name__=='__main__':main()
