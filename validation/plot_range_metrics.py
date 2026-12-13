"""Draw only measured total-power samples, using area-preserving ring sums."""
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.patches import Patch
from matplotlib import font_manager
from range_metrics import ROOT, MODES, db

FONT=font_manager.FontProperties(fname='C:/Windows/Fonts/msyh.ttc').get_name()
mpl.rcParams.update({'font.family':FONT,'font.size':10,'axes.unicode_minus':False,
                     'text.color':'#192f43','axes.labelcolor':'#324a60',
                     'axes.edgecolor':'#c9d3db','xtick.color':'#476175','ytick.color':'#476175'})
LABELS=['全开参考','仅关补射','仅关加密','两项都关']
COLORS=['#172f49','#136eaa','#008574','#d64721']

def curves(data):
    fig,axes=plt.subplots(3,3,figsize=(14,9),gridspec_kw={'height_ratios':[1.3,1,1]})
    fig.subplots_adjust(left=.075,right=.98,bottom=.115,top=.85,hspace=.31,wspace=.21)
    fig.text(.075,.946,'正北剖面   /   总混响曲线与地图分窗差异',size=18,weight='bold')
    for j,(km,d) in enumerate(data.items()):
        ax,bx,cx=axes[:,j]
        ax.set_title(str(km)+' km',fontsize=13,loc='left',weight='bold')
        t=d['t_s']; tw=d['window_end_s']
        ref=d['full_curve'][2]; z=d['full_map'][2]; denom=z.sum(0)
        for i,mode in enumerate(MODES):
            test=d[mode+'_curve'][2]
            opts={'color':COLORS[i],'lw':1.3 if i else 2.8,
                  'ls':['-','--','-.',(0,(4,1))][i],'label':LABELS[i]}
            ax.plot(t,db(test),**opts)
            if i:
                bx.plot(t,db(test)-db(ref),**opts)
                diff=100*np.abs(d[mode+'_map'][2]-z).sum(0)
                vals=np.divide(diff,denom,out=np.full_like(denom,np.nan),where=denom>0)
                cx.plot(tw,np.where(vals>0,vals,np.nan),**opts)
        ax.set_ylim(-162,-25)
        bx.axhline(0,color='#637785',lw=.7,zorder=0)
        cx.set_yscale('log')
        cx.set_ylim(1e-6,160)
        cx.set_xlabel('时间窗右端 / s')
        for a in axes[:,j]:
            a.set_xlim(0,t[-1])
            a.grid(color='#d5dfe6',lw=.55)
            a.set_axisbelow(True)
            a.spines[['right','top']].set_visible(False)
            a.axvline(.5,ls=':',color='#8e9fae',lw=1)
    axes[0,0].set_ylabel('相对混响级 / dB')
    axes[1,0].set_ylabel('相对全开差值 / dB')
    axes[2,0].set_ylabel('分窗地图 L1 差异 / %')
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper right',bbox_to_anchor=(.987,.977),
               ncol=4,frameon=False)
    fig.text(.075,.034,'竖虚线标出 0.5 s 脉宽。上两排每 10 ms 取样。底排每 50 ms 将各距离环的绝对功率差相加，再除以该窗全开总功率。低于 0.000001% 的值未显示。',size=10)
    fig.savefig(ROOT/'curves.png',dpi=155)
    plt.close(fig)

def maps(data):
    fig,axes=plt.subplots(3,4,figsize=(15,9))
    fig.subplots_adjust(left=.071,right=.982,bottom=.17,top=.857,hspace=.33,wspace=.15)
    fig.text(.071,.941,'正北剖面   /   距离与时间上的混响分布',size=18,weight='bold')
    fig.text(.071,.899,'每格表示一个距离环在一个 50 ms 时间窗内的平均功率贡献。全开图按各算例的单格峰值归一化。后三列显示相对全开的变化。',size=10)
    for j,(km,d) in enumerate(data.items()):
        ref=d['full_map'][2]; bounds=np.r_[0,d['window_end_s']]
        dist=d['edges_km']
        for i,tag in enumerate(MODES):
            a=axes[j,i]
            x=d[tag+'_map'][2]
            a.set_facecolor('#f1f4f7')
            if not j:
                a.set_title(['全开参考','仅关补射 − 全开','仅关加密 − 全开','两项都关 − 全开'][i],size=12)
            if i==0:
                p=a.pcolormesh(bounds,dist,db(x/x.max()),vmin=-125,vmax=0,cmap='viridis')
                a.set_ylabel(f'{km} km 算例\n距离 / km')
            else:
                diff=db(x)-db(ref)
                q=a.pcolormesh(bounds,dist,diff,vmin=-6,vmax=6,cmap='RdBu_r')
                changed=(ref>0).astype(int)*-1+(x>0).astype(int)
                a.pcolormesh(bounds,dist,np.ma.masked_equal(changed,0),
                             cmap=mpl.colors.ListedColormap(['#602d83','#ecb032']),vmin=-1,vmax=1)
                a.tick_params(labelleft=False)
            if j==2:a.set_xlabel('时间 / s')
            a.set_xlim(0,bounds[-1])
            a.set_ylim(0,km)
    c=fig.colorbar(p,cax=fig.add_axes([.071,.066,.205,.016]),orientation='horizontal',extend='min')
    c.set_label('相对峰值 / dB')
    c=fig.colorbar(q,cax=fig.add_axes([.34,.066,.26,.016]),orientation='horizontal',extend='both')
    c.set_label('两者均有功率时的差值 / dB')
    handles=[Patch(color=color,label=lab) for color,lab in zip(['#602d83','#ecb032','#f1f4f7'],
             ['仅全开有功率','仅对照有功率','均为零'])]
    fig.legend(handles=handles,loc='lower right',bbox_to_anchor=(.985,.039),ncol=3,frameon=False)
    fig.savefig(ROOT/'maps.png',dpi=155)
    plt.close(fig)

if __name__=='__main__':
    data={r:np.load(ROOT/f'km{r}'/'aligned.npz') for r in [1,3,5]}
    curves(data)
    maps(data)
