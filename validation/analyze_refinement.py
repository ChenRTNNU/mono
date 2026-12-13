"""Reproduce comparison metrics from the two small compare_refinement MAT files."""
from pathlib import Path
import csv
import numpy as np
from scipy.io import loadmat
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties

out = Path(__file__).resolve().parent / 'refinement_20261213'
def read(mode):
    return loadmat(out / (mode + '.mat'), simplify_cells=True)

def write(name, rows):
    with (out / name).open('w', newline='', encoding='utf-8-sig') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def db(p):
    p = np.array(p, dtype=float)
    return 10 * np.log10(p, where=p > 0, out=np.full_like(p, np.nan))

full, primary = read('full'), read('primary')
assert full['check']['pass'] and full['check']['domain']
F, P = full['samples'], primary['samples']
end = list(F)[-1]
first = 's0_fan0'
last_grid = end.split('_')[0]
assert end in P and end.endswith('_step')
assert all(s['extra_groups'] == 0 for s in P.values())
for key in F.keys() & P.keys():
    assert np.array_equal(F[key]['edges'], P[key]['edges'])
    assert F[key]['beam_count']==P[key]['beam_count'] and F[key]['ray_step_m']==P[key]['ray_step_m']
print('REFERENCE', end, full['check'])
print('NO_AUX_CHECKS', primary['check'])
dt = full['s']['options']['ReverberationTimeStepS']
tw = full['s']['display_window_s']
nb = round(tw / dt)
edges = np.ravel(F[first]['edges']) * 1000
n = len(edges)-1
labels = ['full','no_aux','no_refine','neither','no_angular_step','no_spatial']
base_end = [key for key in F if key.startswith('s0_')][-1]
cases = [F[end], P[end], F[first], P[first], F[last_grid+'_fan0'], F[base_end]]
if end != last_grid+'_fan1_step':
    labels.append('one_level')
    cases.append(F[last_grid+'_fan1_step'])
if list(P)[-1] != end:
    labels.append('no_aux_native')
    cases.append(P[list(P)[-1]])
assert cases[0]['unresolved']==0
for candidate in cases:
    assert np.allclose(candidate['power'].reshape(2,-1,nb).mean(axis=2),candidate['map_power'].sum(axis=0).T,rtol=1e-11,atol=0)
    assert np.allclose(candidate['power'].mean(axis=1),candidate['target_gate_power'].reshape(2),rtol=1e-11,atol=0)

def component(s,k):
    y=s['power']
    z=s['map_power']
    m=len(s['edges'])-1
    assert m%n==0 and np.allclose(1000*s['edges'][::m//n],edges,rtol=1e-13,atol=1e-12)
    # Nested grids. Sum sector power on shared ring boundaries before comparing.
    z=z.reshape(n,m//n,z.shape[1],2).sum(axis=1)
    return (y[k],z[:,:,k]) if k<2 else (y.sum(axis=0),z.sum(axis=2))

def metrics(ref,test):
    both=(test>0)&(ref>0)
    loss=(ref>0)&(test==0)
    new=(ref==0)&(test>0)
    delta=db(test)-db(ref)
    idx=np.unravel_index(np.nanargmax(abs(delta)),delta.shape)
    return dict(l1_pct=100*abs(test-ref).sum()/ref.sum(),max_abs_db=abs(delta[idx]),
                worst_signed_db=delta[idx],lost=int(loss.sum()),added=int(new.sum()),
                lost_power_pct=100*ref[loss].sum()/ref.sum(),joint=int(both.sum())),idx

rows=[]; time_rows=[]; cell_rows=[]
for k,comp in enumerate(['surface','bottom','total']):
    a,b=component(cases[0],k)
    curves={}; maps={}
    for tag,s in zip(labels,cases):
        y,z=component(s,k)
        curves[tag]=y
        maps[tag]=z
        t,ti=metrics(a,y)
        m,mi=metrics(b,z)
        order=np.argsort(-b.ravel())
        top=order[:1+np.searchsorted(np.cumsum(b.ravel()[order]),.99*b.sum())]
        top_delta=abs(db(z.ravel()[top])-db(b.ravel()[top]))
        assert np.isfinite(top_delta).all()
        row=dict(case=tag,component=comp,beams=s['beam_count'],step_m=s['ray_step_m'],
            rings=len(s['edges'])-1,unresolved_tx=s['unresolved'],mean_power_db=db(y.mean()).item(),
            energy_db=db(y.sum()/a.sum()).item(),energy_pct=100*(y.sum()/a.sum()-1),
            **{'curve_'+key:v for key,v in t.items()},curve_end_s=(ti[0]+1)*dt,
            **{'map_'+key:v for key,v in m.items()},map_r0_m=edges[mi[0]],map_r1_m=edges[mi[0]+1],
            map_end_s=(mi[1]+1)*tw, map_ref_vs_peak_db=db(b[mi]/b.max()).item(),
            top99_cells=len(top),top99_max_abs_db=top_delta.max())
        rows.append(row)
        print(comp,tag,'E dB / %% %.6f %+.5f curve max=%.5f at %.2f l1=%.4f lost=%d map l1=%.4f lost=%d (%.5f%%) max=%.4f unresolved=%d'%
            (row['energy_db'],row['energy_pct'],t['max_abs_db'],row['curve_end_s'],t['l1_pct'],t['lost'],m['l1_pct'],m['lost'],m['lost_power_pct'],m['max_abs_db'],s['unresolved']))
    for i in range(a.size):
        time_rows.append(dict(component=comp,end_s=dt*(i+1),**{key:y[i] for key,y in curves.items()}))
    for i,j in np.ndindex(b.shape):
        cell_rows.append(dict(component=comp,r0_m=edges[i],r1_m=edges[i+1],end_s=tw*(j+1),
                              **{key:z[i,j] for key,z in maps.items()}))
write('comparison.csv',rows)
write('curves_linear.csv',time_rows)
write('common_grid_linear.csv',cell_rows)
per=[]
for tag,tree in [('full',F),('no_aux',P)]:
    for key,s in tree.items():
        per.append(dict(mode=tag,stage=key,cells=len(s['edges'])-1,beams=s['beam_count'],
            step_m=s['ray_step_m'],unresolved_tx=s['unresolved'],extra_groups=s['extra_groups'],
            arrivals_surface=s['counts'][:,0].sum(),arrivals_bottom=s['counts'][:,1].sum(),
            seconds=s['elapsed'],peak_mib=s['peak']/2**20,
            delta_db=db(s['power'].sum()/F[end]['power'].sum()).item()))
write('stages.csv',per)

font = Path('C:/Windows/Fonts/msyh.ttc')
if font.exists():
    plt.rcParams.update({'font.family':FontProperties(fname=font).get_name(),
                         'axes.unicode_minus':False,'font.size':11})
    fig=plt.figure(figsize=(12,5.5),dpi=160,facecolor='#f6f8fb')
    ink='#172d44'
    colors=['#007b79','#315eac','#c25422']
    names=['只关补射','只关加密','两者都关']
    fig.text(.046,.91,'关闭补射和加密后，误差主要出现在哪里？',fontsize=19,weight='bold',color=ink)
    fig.text(.047,.836,'GEBCO 正北径向   /   381 m   /   0.5 s 脉冲   /   以通过验收的完整配置为参照',color='#506479')
    total=[r for r in rows if r['component']=='total'][1:4]
    for j,(metric,title,unit) in enumerate([
            ('curve_max_abs_db','曲线最大绝对差','dB'),
            ('map_l1_pct','地图归一化绝对差','%'),
            ('top99_max_abs_db','主要贡献单元最大绝对差','dB')]):
        ax=fig.add_axes([.13+j*.297,.282,.247,.421],facecolor='none')
        values=[r[metric] for r in total]
        ax.set_title(title+'（'+unit+'）',fontsize=11.8,pad=13,color=ink,loc='left')
        ax.barh([2,1,0],values,height=.47,color=colors)
        for i,v in enumerate(values):
            ax.text(v+max(values)*.025,2-i,f'{v:.5f}' if unit=='dB' else f'{v:.4f}',
                    color=ink,va='center',fontsize=10.5)
        ax.set_xlim(0,max(values)*1.55);ax.set_ylim(-.55,2.55)
        ax.set_yticks([2,1,0],names if j==0 else ['']*3,color=ink)
        ax.tick_params(length=0,pad=10);ax.set_xticks([])
        for side,spine in ax.spines.items():
            spine.set_visible(side=='left');spine.set_color('#c8d4e0')
    fig.text(.047,.157,'地图按相同的 97 个环带和 10 个时窗比较。主要贡献单元按参考功率由高到低选取，累计占总功率的 99%。',color='#415971',fontsize=10.5)
    fig.text(.047,.084,'总功率接近仍可能遗漏局部路径。三组简化配置均未通过或未执行完整验收。',color='#415971',fontsize=10.5)
    fig.savefig(out/'comparison.png')
    plt.close(fig)
