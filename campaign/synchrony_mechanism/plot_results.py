"""Static scientific figures for the campaign's incremental analysis."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def grouped(rows, keys, value):
    groups=defaultdict(lambda:defaultdict(list))
    for row in rows:
        if value in row:
            groups[tuple(row[k] for k in keys)][row['parent']].append(row[value])
    result={}
    for key,parents in groups.items():
        x=np.array([np.mean(v) for v in parents.values()])
        result[key]=(x.mean(),x.std(ddof=1)/np.sqrt(len(x)) if len(x)>1 else np.nan,len(x))
    return result


def main():
    ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True)
    args=ap.parse_args();root=args.root
    results=json.loads((root/'analysis/results.json').read_text())
    out=root/'analysis/figures';out.mkdir(parents=True,exist_ok=True)
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})
    generated=[]
    def save(fig,name):
        fig.tight_layout()
        fig.savefig(out/(name+'.png'),dpi=160)
        fig.savefig(out/(name+'.pdf'))
        plt.close(fig);generated.append(name)

    micro=[x for x in results['micro']['runs'] if x['refresh']==0]
    if micro:
        qs=sorted({x['q'] for x in micro})
        fig,axes=plt.subplots(len(qs),2,figsize=(10,3.8*len(qs)),squeeze=False)
        colors={'bulk':'C0','front':'C1','drop':'C2'}
        stats={v:grouped(micro,['q','geometry','r'],v) for v in
               ('da_one','da_parallel_exact','dm_one_variance_rate','dm_parallel_exact_variance_rate')}
        for j,q in enumerate(qs):
            for geom,c in colors.items():
                rr=sorted({x['r'] for x in micro if x['q']==q and x['geometry']==geom})
                if not rr:continue
                for ax,v,exact in ((axes[j,0],'da_one','da_parallel_exact'),
                                   (axes[j,1],'dm_one_variance_rate','dm_parallel_exact_variance_rate')):
                    observed=[stats[v][q,geom,r][0] for r in rr]
                    errors=[stats[v][q,geom,r][1] for r in rr]
                    predicted=[stats[exact][q,geom,r][0] for r in rr]
                    ax.errorbar(rr,observed,yerr=errors,fmt='o',ms=4,capsize=3,color=c,label=geom)
                    ax.plot(rr,predicted,'--',color=c,lw=1)
                    ax.set_xlabel('Update probability r');ax.grid(alpha=.2)
            axes[j,0].set_title(f'q = {q:g}: one-step activity drift')
            axes[j,0].set_ylabel(r'$E[\Delta\rho]/r$')
            axes[j,1].set_title(f'q = {q:g}: one-step magnetization noise')
            axes[j,1].set_ylabel(r'$\mathrm{Var}(\Delta m)/r$')
            axes[j,1].ticklabel_format(axis='y',style='sci',scilimits=(0,0))
        axes[0,0].legend(title='Points: observed; dashed: exact',fontsize=8)
        fig.suptitle('Conditional moments; error bars are SEM across parent configurations',fontsize=11)
        save(fig,'microscopic_moments')

    prediction=results['micro']['prediction_rows']
    if prediction:
        fig,axes=plt.subplots(2,2,figsize=(10,7),squeeze=False)
        for i,b in enumerate((64,128)):
            for response,c in (('m_one','C0'),('m_two','C1'),('a_two','C2')):
                rows=[dict(x,relative=x['mse']/x['zero_mse']) for x in prediction
                      if x['response']==response and x['block']==b and x['zero_mse']>1e-20]
                stat=grouped(rows,['lag'],'relative')
                lag=sorted(k[0] for k in stat)
                if lag:
                    axes[i,0].errorbar(lag,[stat[t,][0] for t in lag],yerr=[stat[t,][1] for t in lag],
                                       fmt='o-',label=response,color=c,capsize=3)
                if response!='m_one':
                    noise=[dict(x,relative=x['sampling_noise_mse']/x['zero_mse']) for x in rows if 'sampling_noise_mse' in x]
                    floor=grouped(noise,['lag'],'relative');tt=sorted(k[0] for k in floor)
                    if tt:axes[i,0].plot(tt,[floor[t,][0] for t in tt],':',color=c,alpha=.7,label=response[0]+' sampling floor')
            for response,c in (('var_m','C0'),('var_a','C1')):
                rows=[x for x in prediction if x['response']==response and x['block']==b and 'log_mse' in x]
                stat=grouped(rows,['lag'],'log_mse');lag=sorted(k[0] for k in stat)
                if lag:
                    axes[i,1].plot(lag,[np.sqrt(stat[t,][0]) for t in lag],'o-',label=response,color=c)
            clones={x['clones'] for x in prediction if 'clones' in x}
            if len(clones)==1:
                from scipy.special import polygamma
                floor=float(np.sqrt(polygamma(1,(next(iter(clones))-1)/2)))
                axes[i,1].axhline(floor,color='gray',ls=':',label='Gaussian sampling floor')
            axes[i,0].axhline(1,color='k',ls='--',lw=.8)
            axes[i,0].set_ylabel('MSE / zero-drift MSE')
            axes[i,1].set_ylabel('RMS log variance ratio')
            for ax in axes[i]:
                ax.set_xscale('log',base=2);ax.set_xlabel('Physical lag');ax.set_title(f'Block size {b}');ax.grid(alpha=.2)
        for ax in axes[0]:ax.legend(fontsize=7,ncols=2)
        fig.suptitle('Frozen held-out predictions; pooling here is descriptive, inspect protocol-specific errors',fontsize=10)
        save(fig,'heldout_closure')

    macro=results['macro']
    fronts=macro.get('eligible_fronts',macro['fronts'])
    if fronts:
        fig,ax=plt.subplots(figsize=(7,4.5))
        for r,lam,L in sorted({(x['r'],x['refresh'],x['L']) for x in fronts}):
            rows=sorted([x for x in fronts if x['r']==r and x['refresh']==lam and x['L']==L],key=lambda x:x['q'])
            for x in rows:
                ci=x['ci95']
                if ci:ax.plot([x['q']]*2,ci,color='gray',lw=1)
            ax.plot([x['q'] for x in rows],[x['mean'] for x in rows],'o-',ms=4,label=f'r={r:g}, refresh={lam:g}, L={L}')
        ax.axhline(0,color='k',lw=.8);ax.set_xlabel('q');ax.set_ylabel('Absorbing-front speed per physical time')
        ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0));ax.legend(fontsize=8);ax.grid(alpha=.2)
        ax.set_title('Front velocities passing the bulk-reference screen\nIntervals bootstrap independent parents',fontsize=10)
        save(fig,'front_speeds')
    else:
        # Remove a formerly generated figure if a newly available control
        # invalidates its reference. Do not leave a stale calibration plot.
        for extension in ('png','pdf'):(out/f'front_speeds.{extension}').unlink(missing_ok=True)

    refresh_bulk=[x for x in macro['runs'] if x['kind']=='evolve' and x['geometry']=='bulk' and x['refresh']>0]
    if refresh_bulk:
        levels=sorted({x['refresh'] for x in refresh_bulk})
        fig,axes=plt.subplots(1,len(levels),figsize=(6*len(levels),4),squeeze=False)
        qs=sorted({x['q'] for x in refresh_bulk})
        colors={q:plt.cm.viridis(i/max(1,len(qs)-1)*.9) for i,q in enumerate(qs)}
        for ax,lam in zip(axes.ravel(),levels):
            labelled=set()
            for row in refresh_bulk:
                if row['refresh']!=lam:continue
                data=np.loadtxt(root/'out'/row['id']/'series.txt');positive=data[:,0]>0;q=row['q']
                ax.plot(data[positive,0]*row['r'],data[positive,2],color=colors[q],alpha=.65,
                        label=f'q={q:g}' if q not in labelled else None,lw=1)
                labelled.add(q)
            ax.set_xscale('log');ax.set_yscale('log');ax.set_xlabel('Physical time')
            ax.set_ylabel('Unseeded bond activity');ax.set_title(f'Neighbour refresh = {lam:g}')
            ax.legend(fontsize=8);ax.grid(alpha=.2)
        fig.suptitle('Completed broad-scan controls; curves are individual parents',fontsize=10)
        save(fig,'refresh_bulk_activity')

    table={x['id']:x for x in macro['runs']}
    spatial_curves=macro.get('bulk_curves',[])
    for r,lam,L in sorted({(table[c['id']]['r'],table[c['id']]['refresh'],table[c['id']]['L']) for c in spatial_curves}):
        selected=[c for c in spatial_curves if tuple(table[c['id']][k] for k in ('r','refresh','L'))==(r,lam,L)]
        qs=sorted({table[c['id']]['q'] for c in selected});size=L//8
        fig,axes=plt.subplots(1,3,figsize=(12,3.8));labelled=set()
        for curve in selected:
            row=table[curve['id']];q=row['q'];color=plt.cm.viridis(qs.index(q)/max(1,len(qs)-1)*.9)
            data=np.loadtxt(root/'out'/curve['id']/'series.txt');keep=data[:,0]>0
            axes[0].plot(data[keep,0]*r,data[keep,2],color=color,lw=.8,alpha=.65,
                         label=f'q={q:g}' if q not in labelled else None)
            labelled.add(q)
            tt=np.array(curve['tau']);keep=tt>0
            axes[1].plot(tt[keep],np.array(curve['block_m2'][str(size)])[keep],color=color,lw=.8,alpha=.65)
            axes[2].plot(tt[keep],np.array(curve['global_m'])[keep]**2,color=color,lw=.8,alpha=.65)
        axes[0].set_yscale('log');axes[0].set_ylabel('Bond activity');axes[0].legend(fontsize=7,ncols=2)
        axes[1].set_ylabel(rf'$\langle m_{{{size}}}^2\rangle$');axes[2].set_ylabel('Global magnetization squared')
        for ax in axes[1:]:ax.set_ylim(-.03,1.03)
        for ax in axes:ax.set_xscale('log');ax.set_xlabel('Physical time');ax.grid(alpha=.2)
        fig.suptitle(f'Completed bulk runs: r={r:g}, refresh={lam:g}, L={L}; individual parents',fontsize=10)
        save(fig,f'bulk_dynamics_r{r:g}_refresh{lam:g}_L{L}')
    steady_groups={tuple(x[k] for k in ('r','refresh','q','L')) for x in macro.get('front_screen_groups',[])
                   if x.get('all_references_steady')}
    front_curves=[x for x in macro['curves'] if table[x['id']]['geometry']=='front' and
                  tuple(table[x['id']][k] for k in ('r','refresh','q','L')) in steady_groups]
    if front_curves:
        protocols=sorted({(table[x['id']]['r'],table[x['id']]['refresh'],table[x['id']]['L']) for x in front_curves})
        cols=min(3,len(protocols));nrows=(len(protocols)+cols-1)//cols
        fig,axes=plt.subplots(nrows,cols,figsize=(5.3*cols,3.8*nrows),squeeze=False)
        for ax,protocol in zip(axes.ravel(),protocols):
            selected=[x for x in front_curves if (table[x['id']]['r'],table[x['id']]['refresh'],table[x['id']]['L'])==protocol]
            qs=sorted({table[x['id']]['q'] for x in selected});labelled=set()
            for curve in selected:
                row=table[curve['id']];q=row['q'];color=plt.cm.viridis(qs.index(q)/max(1,len(qs)-1)*.9)
                ax.plot(np.array(curve['tau'])/1e6,np.array(curve['value'],float)/row['L'],color=color,alpha=.6,
                        label=f'q={q:g}' if q not in labelled else None,lw=1)
                labelled.add(q)
            ax.axhline(.5,color='gray',ls=':',lw=.8);ax.axhline(0,color='gray',lw=.6)
            ax.set_xlabel('Physical time / 1e6');ax.set_ylabel('Absorbing-band width / L')
            ax.set_title(f'r={protocol[0]:g}, refresh={protocol[1]:g}, L={protocol[2]}');ax.legend(fontsize=8);ax.grid(alpha=.2)
        for ax in axes.ravel()[len(protocols):]:ax.axis('off')
        fig.suptitle('Front motion with stable-reference screens; early exits remain visible',fontsize=10)
        save(fig,'front_widths')
    drops=[x for x in macro['curves'] if table[x['id']]['geometry'] in ('drop','active_drop')]
    if drops:
        panels=sorted({(table[x['id']]['r'],table[x['id']]['q'],table[x['id']]['geometry']) for x in drops})
        cols=min(3,len(panels));rows=(len(panels)+cols-1)//cols
        fig,axes=plt.subplots(rows,cols,figsize=(4.2*cols,3.5*rows),squeeze=False)
        for ax,key in zip(axes.ravel(),panels):
            selected=[x for x in drops if tuple(table[x['id']][k] for k in ('r','q','geometry'))==key]
            radii=sorted({table[x['id']]['R0'] for x in selected})
            for curve in selected:
                row=table[curve['id']];color=plt.cm.viridis(radii.index(row['R0'])/max(1,len(radii)-1)*.85)
                ax.plot(np.array(curve['tau'])/1e6,np.array(curve['value'],float),color=color,alpha=.65,lw=.8)
            ax.set_title(f'r={key[0]:g}, q={key[1]:g}\n{key[2]}',fontsize=10)
            ax.set_xlabel('Physical time / 1e6');ax.set_ylabel('Equimolar radius');ax.grid(alpha=.2)
        for ax in axes.ravel()[len(panels):]:ax.axis('off')
        save(fig,'droplet_radii')
    from bulk_correlations import analyze as analyze_bulk_correlations
    generated.extend(analyze_bulk_correlations(root))
    from front_fluctuations import analyze as analyze_front_fluctuations
    generated.extend(analyze_front_fluctuations(root))
    from droplet_montages import analyze as analyze_droplet_montages
    generated.extend(analyze_droplet_montages(root))
    print(json.dumps(dict(figures=generated,completed=results['completed'],total=results['total'])))


if __name__=='__main__':main()
