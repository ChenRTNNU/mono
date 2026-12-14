"""Recheck saved MATLAB sector powers and compare the two map presets."""
import csv
from pathlib import Path
import numpy as np
from scipy.io import loadmat

ROOT = Path(__file__).resolve().parent / 'map_modes_20261213'
NAMES = {1:'东海近岸',3:'黄海',5:'南海陆架',2:'南海深水短窗',7:'南海深水长窗',6:'东海默认长窗',4:'东海正北对照'}


def read(site, mode):
    paths=list(ROOT.rglob(f'site{site}_{mode}.mat'))
    assert len(paths)==1, paths
    d=loadmat(paths[0],simplify_cells=True)
    s=d['s']
    n=s['bearing_count']
    assert s['computation_mode']==mode
    # MATLAB string objects are opaque in v7 MAT files. Read numeric flags.
    assert d['quality']['csv']['spatial_checked']==0
    assert d['quality']['csv']['spatial_converged']==0
    assert not d['quality']['csv']['boundary_sampling_checked']
    assert np.all(d['beams']==(721 if mode=='quick' else 1441))
    if n==1:
        d['values']=[d['values']]
        d['edges']=[d['edges']]
    assert len(d['values'])==n
    win=round(s['display_window_s']/s['options']['ReverberationTimeStepS'])
    actual=d['y'].reshape(2,-1,win).mean(2)
    mapped=np.zeros_like(actual)
    for z,edges in zip(d['values'],d['edges']):
        assert z.shape[0]+1==len(edges) and np.all(np.diff(edges)>0)
        assert np.isfinite(z).all() and (z>=0).all()
        mapped+=z.sum(0).T
    np.testing.assert_allclose(actual,mapped,atol=0,rtol=1e-10)
    if site==6:
        assert len(d['coverage'])==d['y'].shape[1]
        assert np.all(np.diff(d['coverage'].astype(int))<=0)
        assert np.count_nonzero(d['domain']=='coastal_depth_cutoff')==4
    if site==2:
        assert (actual[1]==0).all()
    return d


def compare(quick,balanced):
    np.testing.assert_array_equal(quick['cfg']['azimuth_deg'],balanced['cfg']['azimuth_deg'])
    np.testing.assert_array_equal(quick['cfg']['ssp_m_mps'],balanced['cfg']['ssp_m_mps'])
    np.testing.assert_array_equal(quick['steps'],2*balanced['steps'])
    a=quick['y'].sum(0)
    b=balanced['y'].sum(0)
    ok=(a>0)&(b>0)
    dif=np.abs(10*np.log10(a[ok]/b[ok]))
    worst=np.flatnonzero(ok)[dif.argmax()]
    dt=quick['s']['options']['ReverberationTimeStepS']
    num=den=missing=0
    for i,(x,y) in enumerate(zip(quick['values'],balanced['values'])):
        np.testing.assert_allclose(quick['edges'][i],balanced['edges'][i][::2],rtol=0,atol=1e-12)
        x=x.sum(2)
        y=(y[::2]+y[1::2]).sum(2)
        num+=np.abs(x-y).sum()
        den+=y.sum()
        missing+=int(((x==0)&(y>0)).sum())
    return dict(speedup=balanced['elapsed']/quick['elapsed'],max_curve_db=dif.max(),
                p95_curve_db=np.percentile(dif,95),one_sided_bins=int(((a>0)^(b>0)).sum()),
                worst_time_s=(worst+1)*dt,worst_signed_db=10*np.log10(a[worst]/b[worst]),
                worst_balanced_vs_peak_db=10*np.log10(b[worst]/b.max()),
                energy_delta_pct=100*(a.sum()/b.sum()-1),map_l1_pct=100*num/den,
                positive_only_in_balanced=missing)


def write(name,rows):
    with (ROOT/name).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def main():
    timings=[];diffs=[]
    for site,label in NAMES.items():
        modes=['quick'] if site==6 else ['quick','balanced']
        samples=[]
        for mode in modes:
            d=read(site,mode)
            samples.append(d)
            s=d['s']
            row=dict(site=site,region=label,mode=mode,lon=s['longitude'],lat=s['latitude'],
                     bearings=s['bearing_count'],radius_km=s['maximum_range_km'],duration_s=s['duration_s'],
                     seconds=d['elapsed'],peak_batch_mib=np.max(d['peak']),reuse=int(np.count_nonzero(d['reuse'])),
                     unresolved_bearings=int(np.count_nonzero(d['missing'])),max_residual=np.max(d['rel']),
                     valid_bins=int(np.sum(d['coverage'])) if 'coverage' in d else d['y'].shape[1],
                     total_bins=d['y'].shape[1])
            timings.append(row)
            print(site,mode,round(row['seconds'],2),round(row['peak_batch_mib'],2),row['valid_bins'])
        if len(samples)==2:
            diffs.append(dict(site=site,region=label,**compare(*samples)))
    write('timing.csv',timings)
    write('comparison.csv',diffs)
    print('SECTOR_POWER_AUDIT_PASS')


if __name__=='__main__':
    main()
