"""Render the reconstructed source and the independent geometry test."""
import json

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import PchipInterpolator

from audit_expansion_history import A1, A2, Background, OUT

DEST=OUT.parents[1]/'figures/physical_history_audit.png'


def main():
    g=json.loads((OUT/'geometry.json').read_text())['fits']
    blue,red,teal='#285799','#b54832','#087e75'
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,
                         'axes.spines.right':False,'axes.titlelocation':'left','axes.labelcolor':'#263644',
                         'axes.edgecolor':'#66727b','xtick.color':'#394b56','ytick.color':'#394b56'})
    fig,axes=plt.subplots(1,2,figsize=(10.2,3.85),layout='constrained')
    left,right=axes
    bg=Background()
    A=np.linspace(A1,A2,601)
    for d,c,label in [(-.003,blue,'Negative pulse'),(.003,red,'Positive pulse')]:
        a,_,_,x,y=bg.quantities(A,d)
        left.plot(a,y/x-1,c=c,label=label,lw=2.3)
    left.axhspan(-1.34,-1,color='#f2e8e3',zorder=-5)
    left.axhline(-1,color='#4d545a',ls='--',lw=1)
    left.text(.311,-1.318,'Requires '+r'$w<-1$',fontsize=9,color='#68463a')
    left.set(xlim=(.3,.9),ylim=(-1.34,-.67),xlabel='Actual scale factor (today = 1)',
             ylabel=r'Dark-energy equation of state $w$',title='A   Dark energy required by the old pulses')
    left.legend(loc='upper right',fontsize=8.5,frameon=False)
    for key,color,ls,label in [('sn','#8d6a35','--','Pantheon+'),('bao',blue,':','DESI BAO'),
                              ('joint',teal,'-','Combined')]:
        fit=g[key]
        nodes=dict(fit['profile_grid'])
        nodes[fit['best']['delta']]=0.
        for val in fit['fitted_omega']:
            nodes[val['delta']]=val[key]-fit['best'][key]
        for val in fit['profile_intervals_delta']['3.841459']:
            if val is not None:
                nodes[val]=3.841459
        x,y=np.array(sorted(nodes.items())).T
        xx=np.linspace(-.010,.006,601)
        right.plot(100*xx,PchipInterpolator(x,y)(xx),c=color,ls=ls,label=label,lw=2.4 if key=='joint' else 1.6)
    joint=g['joint']
    for row,color in zip(joint['fitted_omega'],[blue,'#424b51',red],strict=True):
        right.scatter(100*row['delta'],row['joint']-joint['best']['joint'],color=color,ec='white',s=45,zorder=5)
    right.axhline(3.841459,color='#707879',lw=1,ls='--',zorder=0)
    right.text(-.985,4.13,'95% threshold',fontsize=8.5,color='#596164',
               bbox=dict(facecolor='white',edgecolor='none',pad=.7))
    right.set(xlim=(-1.,.6),ylim=(0,14),xlabel=r'Peak signed change in $\ln a$ at equal time (%)',
              ylabel=r'Profile $\Delta\chi^2$ from each best fit',title='B   Distances measured across the sky')
    right.legend(loc='upper center',frameon=False,fontsize=8.5)
    fig.savefig(DEST,dpi=190,facecolor='white')
    plt.close(fig)


def velocity_scales():
    from matplotlib.font_manager import fontManager
    from matplotlib.ticker import FixedLocator, FuncFormatter
    astro=json.loads((OUT/'astrometry_forecast.json').read_text())
    peak=max(astro[k]['summary']['all_distances_scatter']['max_transverse_velocity_contrast_kms']
             for k in ('central_host','resolved_hosts'))
    rows={r['name']:r for r in astro['external']['rows']}
    aqua,tuc=rows['Aquarius (DDO 210)'],rows['Tucana']
    one_axis=4.7404704635*aqua['D_mpc']*np.sqrt(aqua['observation_cov_muasyr_squared'][0][0])
    misses=[np.linalg.norm(tuc['models'][k]['residual_kms']) for k in ('central_host','resolved_hosts')]
    fonts={f.name for f in fontManager.ttflist}
    cjk=next((name for name in ('Noto Sans CJK SC','Noto Sans CJK JP','Source Han Sans SC') if name in fonts),None)
    with plt.rc_context({'font.family':cjk or 'DejaVu Sans','font.size':11}):
        fig,ax=plt.subplots(figsize=(8.1,2.65),layout='constrained')
        ax.set_xscale('log')
        labels=(['仙女座 XVIII｜两种膨胀历史的最大预测差','宝瓶座矮星系｜哈勃单方向测量误差','杜鹃座矮星系｜模型与实测横向速度差']
                if cjk else ['And XVIII | Maximum history signal','Aquarius | HST one-axis uncertainty',
                             'Tucana | Model minus measured transverse velocity'])
        palette=['#0b776e','#4a7395','#b74831']
        for y,x,label,color in zip([2,1,0],[peak,one_axis,min(misses)],
                                   [f'{peak:.4f}',f'{one_axis:.1f}',f'{min(misses):.0f}–{max(misses):.0f}'],
                                   palette,strict=True):
            ax.scatter(x,y,s=68,c=color,zorder=3)
            ax.annotate(label,(x,y),xytext=(9,1),textcoords='offset points',va='center',color=color,fontsize=11)
        ax.plot(misses,[0,0],color=palette[-1],lw=3)
        ax.set_yticks([2,1,0],labels)
        ax.tick_params(axis='y',length=0,pad=8)
        ax.set_xlim(.009,850);ax.set_ylim(-.55,2.55)
        ax.xaxis.set_major_locator(FixedLocator([.01,.1,1.,10.,100.]))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
        ax.tick_params(axis='x',which='minor',length=0)
        ax.grid(axis='x',which='major',color='#d6dedd',lw=.9)
        ax.set_xlabel('横向速度（公里/秒，对数刻度）' if cjk else 'Transverse speed (km/s, logarithmic scale)')
        ax.spines['left'].set_visible(False)
        fig.savefig(DEST.with_name('local_velocity_scales.png'),dpi=180,facecolor='white')
        plt.close(fig)


if __name__=='__main__':
    main()
    velocity_scales()
