"""Numerical and timing comparisons for the 1, 3 and 5 km single radial runs."""
from pathlib import Path
import csv
import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parent / 'range_comparison_20261213'
MODES = ['full', 'primary', 'no_refine', 'neither']
PARTS = ['surface','bottom','total']


def load(km, mode):
    return loadmat(ROOT/f'km{km}'/(mode+'.mat'), simplify_cells=True)


def write_csv(name, rows):
    if not rows:
        return
    with (ROOT/name).open('w', encoding='utf-8-sig', newline='') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def db(x):
    x=np.asarray(x, float)
    return 10*np.log10(x, where=x>0, out=np.full_like(x, np.nan))


def end(d):
    return list(d['samples'].values())[-1]


def compare(a, b):
    a,b=[np.asarray(x,dtype=float) for x in (a,b)]
    assert a.shape==b.shape and np.isfinite([a,b]).all() and min(a.min(),b.min())>=0
    delta=db(b)-db(a)
    ok=np.isfinite(delta)
    missed=(a>0)&(b==0)
    new=(a==0)&(b>0)
    out=dict(energy_pct=100*(b.sum()/a.sum()-1),energy_db=float(db(b.sum()/a.sum())),
             l1_pct=100*np.abs(b-a).sum()/a.sum(), abs_db_max=np.nanmax(abs(delta)),
             abs_db_p95=np.nanpercentile(abs(delta),95), nonzero_ref=int((a>0).sum()),
             valid=int(ok.sum()), lost=int(missed.sum()),added=int(new.sum()),
             lost_power_pct=100*a[missed].sum()/a.sum())
    return out, np.unravel_index(np.nanargmax(abs(delta)),a.shape)


def arrays(s, coarse, bins):
    """Keep the two interfaces separate and sum nested ring contributions."""
    n=len(coarse)-1
    factor=(len(s['edges'])-1)//n
    np.testing.assert_allclose(s['edges'][::factor],coarse,atol=1e-13,rtol=0)
    z=s['map_power']
    y=s['power']
    g=np.asarray(s['target_gate_power']).reshape(2,-1)
    z=z.reshape(n,factor,z.shape[1],2).sum(axis=1).transpose(2,0,1)
    windows=y.reshape(2,-1,bins).mean(axis=2)
    assert np.abs(windows-z.sum(axis=1)).sum()/windows.sum()<1e-10
    return [np.concatenate([x, x.sum(axis=0,keepdims=True)]) for x in (y,z,g)]


def process(km, allrows, timing, stages, controls):
    data={key:load(km,key) for key in MODES}
    settings=data['full']['s']
    dt=settings['options']['ReverberationTimeStepS']
    width=settings['display_window_s']
    pulse=settings['options']['PulseDurationS']
    dur=settings['duration_s']
    edges=data['full']['samples']['s0_fan0']['edges']
    assert abs(edges[-1]-km)<1e-10
    t=np.arange(1,1+round(dur/dt))*dt
    idx=round(pulse/dt)
    late=slice(idx,None)
    late_map=slice(round(pulse/width),None)
    cases={}
    for tag,d in data.items():
        assert d['check']['domain'] and d['s']['duration_s']==dur
        for key in ['terrain_km_m','ssp_m_mps','azimuth_deg','source_depth_m','receiver_depth_m',
                    'longitude','latitude','transmit_pattern_file','receive_pattern_file',
                    'transmit_attitude_deg','receive_attitude_deg','receiver_gain_db','map_window_s']:
            assert np.array_equal(data['full']['cfg'][key],d['cfg'][key])
        for key,value in data['full']['cfg']['options'].items():
            if key!='ReverberationMaxSpatialRefinements':
                np.testing.assert_equal(d['cfg']['options'][key],value)
        v=end(d)
        cases[tag]=arrays(v,edges,round(width/dt))
        checks=d['checks']
        valid=bool(checks) and all(h['accepted'] for h in checks.values()) and d['check']['pass']
        early=next((h['wall'] for h in checks.values() if not h['accepted']),np.nan)
        if tag in ['primary','neither']:
            assert all(s['extra_groups']==0 for s in d['samples'].values())
        if tag in ['no_refine','neither']:
            other='full' if tag=='no_refine' else 'primary'
            assert len(d['samples'])==1 and not checks
            for key in ['edges','power','map_power','counts','target_gate_power']:
                np.testing.assert_array_equal(v[key],data[other]['samples']['s0_fan0'][key])
        timing.append(dict(km=km,mode=tag,duration_s=dur,seconds=d['elapsed'],
            ratio=data['full']['elapsed']/d['elapsed'],first_reject_s=early,
            checked=int(bool(checks)),all_pass=int(valid),ray_final=d['check']['ray'],
            spatial=d['check']['spatial'],cells=d['check']['cells'],beam=d['check']['beam'],
            step_m=d['check']['step'],unresolved_tx=v['unresolved'],evaluations=len(d['samples']),
            peak_mib=max(s['peak'] for s in d['samples'].values())/2**20,
            gate_diff_db=d['check']['gate_db'],time_diff_db=d['check']['time_db']))
        for key,h in checks.items():
            stages.append(dict(km=km,mode=tag,grid=key,ray_pass=h['accepted'],beam=h['beam'],
                         density_db=h['density_db'],shift_db=h['shift_db'],step_db=h['step_db'],
                         changes=np.sum(h['support_changes']),unresolved_max=np.max(h['unresolved']),wall=h['wall']))
    for key in data['full']['samples'].keys():
        if key not in data['primary']['samples']:continue
        a,b=[data[tag]['samples'][key] for tag in ['full','primary']]
        if a['ray_step_m']!=b['ray_step_m'] or a['beam_count']!=b['beam_count']:continue
        np.testing.assert_array_equal(a['edges'],b['edges'])
        c=compare(a['power'].sum(0),b['power'].sum(0))[0]
        m=compare(a['map_power'].sum(2),b['map_power'].sum(2))[0]
        controls.append(dict(km=km,stage=key,beam=a['beam_count'],cells=len(a['edges'])-1,
                             step_m=a['ray_step_m'],full_s=a['elapsed'],primary_s=b['elapsed'],
                             full_tx=a['unresolved'],primary_tx=b['unresolved'],
                             curve_max_db=c['abs_db_max'],curve_l1_pct=c['l1_pct'],map_l1_pct=m['l1_pct']))
    curves=[]; npz=dict(edges_km=edges,t_s=t,window_end_s=np.arange(1,len(t)//round(width/dt)+1)*width)
    for tag,(y,z,g) in cases.items():
        npz[tag+'_curve']=y
        npz[tag+'_map']=z
        npz[tag+'_gate']=g
    np.savez_compressed(ROOT/f'km{km}'/'aligned.npz',**npz)
    for i,comp in enumerate(PARTS):
        y,z,g=[x[i] for x in cases['full']]
        outer=edges[:-1]>=km/2
        order=np.argsort(-z.ravel())
        core=order[:1+np.searchsorted(np.cumsum(z.ravel()[order]),.99*z.sum())]
        for j,time in enumerate(t):
            curves.append(dict(component=comp,end_s=round(time,6),
                              **{tag:xs[0][i,j] for tag,xs in cases.items()}))
        for tag,xs in cases.items():
            yt,zt,gt=[x[i] for x in xs]
            wt=z.sum(axis=0)
            active=wt>0
            wl1=100*np.abs(zt-z).sum(axis=0)[active]/wt[active]
            row=dict(km=km,mode=tag,component=comp,outer_start_km=edges[:-1][outer][0],
                     outer_share_pct=100*z[outer].sum()/z.sum(),tail_share_pct=100*y[late].sum()/y.sum(),
                     window_l1_pct_p95=np.percentile(wl1,95),window_l1_pct_max=wl1.max(),
                     worst_window_end_s=width*(1+np.flatnonzero(active)[wl1.argmax()]))
            for name,a,b in [('curve',y,yt),('map',z,zt),('gate',g,gt),('tail',y[late],yt[late]),
                             ('outer',z[outer],zt[outer]),
                             ('late_map',z[:,late_map],zt[:,late_map]),('core',z.ravel()[core],zt.ravel()[core])]:
                m,worst=compare(a,b)
                row.update({name+'_'+key:val for key,val in m.items()})
                if name=='curve':
                    row['curve_worst_end_s']=t[worst[0]]
                    row['curve_worst_signed_db']=db(b[worst])-db(a[worst])
                    row['curve_worst_ref_vs_peak_db']=db(a[worst]/a.max())
                if name=='map':
                    row['map_worst_r0_m']=1000*edges[worst[0]]
                    row['map_worst_r1_m']=1000*edges[worst[0]+1]
                    row['map_worst_end_s']=width*(worst[1]+1)
                    row['map_worst_ref_vs_peak_db']=db(a[worst]/a.max())
            allrows.append(row)
            if comp=='total':
                print(km,tag,'seconds %.3f, energy %+.5f%% curve max %.5f dB late max %.5f dB map L1 %.5f%% late %.5f%% top99 max %.5f dB lost %d' %
                      (data[tag]['elapsed'],row['curve_energy_pct'],row['curve_abs_db_max'],row['tail_abs_db_max'],
                       row['map_l1_pct'],row['late_map_l1_pct'],row['core_abs_db_max'],row['map_lost']))
    write_csv(f'km{km}/curves.csv',curves)


def sensitivity(km, probes, cutoffs):
    """Compare actual intermediate samples with the final reference on common bins."""
    d=load(km,'full')
    s=d['samples']
    edges=s['s0_fan0']['edges']
    outer=edges[:-1]>=km/2
    data=np.load(ROOT/f'km{km}'/'aligned.npz')
    ref=data['full_curve'][2]
    z=data['full_map'][2]
    for mode in MODES[1:]:
        u=data[mode+'_curve'][2]
        for span in (40,60,80,100):
            ok=ref>=ref.max()*10**(-span/10)
            assert (u[ok]>0).all()
            cutoffs.append(dict(km=km,mode=mode,span_db=span,count=ok.sum(),
                                curve_max_db=np.abs(db(u[ok]/ref[ok])).max()))
    for label,v in s.items():
        y,m,_=arrays(v,edges,5)
        w=z.sum(0)
        wl1=100*np.abs(m[2]-z).sum(0)/w
        probes.append(dict(km=km,stage=label,beam=v['beam_count'],cells=len(v['edges'])-1,
                 step_m=v['ray_step_m'],sample_s=v['elapsed'],unresolved_tx=v['unresolved'],
                 curve_max_db=compare(ref,y[2])[0]['abs_db_max'],
                 map_l1_pct=compare(z,m[2])[0]['l1_pct'],
                 outer_l1_pct=compare(z[outer],m[2,outer])[0]['l1_pct'],
                 window_l1_pct_p95=np.percentile(wl1,95)))


if __name__=='__main__':
    rows=[];timing=[];stages=[];controls=[]
    probes=[];cutoffs=[]
    for km in (1,3,5):
        if all((ROOT/f'km{km}'/(name+'.mat')).is_file() for name in MODES):
            process(km,rows,timing,stages,controls)
            sensitivity(km,probes,cutoffs)
    write_csv('probes.csv',probes)
    write_csv('cutoffs.csv',cutoffs)
    write_csv('metrics.csv',rows)
    write_csv('timing.csv',timing)
    write_csv('sampling.csv',stages)
    write_csv('matched.csv',controls)
