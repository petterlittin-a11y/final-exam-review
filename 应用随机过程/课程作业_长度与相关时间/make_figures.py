"""Scientific figures from the saved simulation outputs."""
from pathlib import Path
import csv
import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import fontManager, FontProperties
from simulate import continuous_variance

BASE=Path(__file__).resolve().parent
DATA=BASE/'data'
FIG=BASE/'figures'
COLORS={'gaussian':'#23659a','telegraph':'#c46a25'}
LABELS={'gaussian':'低通高斯噪声','telegraph':'随机电报噪声'}


def read(name):
    out=[]
    for row in csv.DictReader((DATA/name).open(encoding='utf-8-sig')):
        out.append({k:(v if k=='model' else float(v)) for k,v in row.items()})
    return out


def setup():
    for font in [Path('C:/Windows/Fonts/simhei.ttf'),Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')]:
        if font.exists():
            fontManager.addfont(str(font))
            plt.rcParams['font.family']=['DejaVu Sans',FontProperties(fname=str(font)).get_name()]
            break
    plt.rcParams.update({'font.size':10,'axes.titlesize':11,'axes.labelsize':10,
                         'legend.fontsize':8.5,'xtick.labelsize':9,'ytick.labelsize':9,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.unicode_minus':False,'savefig.facecolor':'white',
                         'figure.facecolor':'white','mathtext.fontset':'stix'})


def finish(fig,name):
    fig.savefig(FIG/name,dpi=240,bbox_inches='tight',pad_inches=.08)
    plt.close(fig)


def main():
    FIG.mkdir(exist_ok=True)
    setup()
    means=read('mean_summary.csv')
    tau=read('tau_summary.csv')
    sampling=read('sampling_summary.csv')
    acf=read('acf_validation.csv')
    paths=np.load(DATA/'example_paths.npz')
    delta=float(paths['delta'])

    fig,axs=plt.subplots(1,2,figsize=(7.2,2.7),layout='constrained')
    for j,model in enumerate(['gaussian','telegraph']):
        x=paths[model][0,:401]
        axs[0].plot(np.arange(1,len(x)+1)*delta,x,label=LABELS[model],
                    color=COLORS[model],lw=1.1,alpha=.9,
                    drawstyle='steps-post' if model=='telegraph' else 'default')
        rr=[r for r in acf if r['model']==model]
        axs[1].plot([r['lag_s'] for r in rr],[r['empirical_known_mean'] for r in rr],
                    label=LABELS[model],color=COLORS[model],lw=1.5)
    xx=np.linspace(0,5,201)
    axs[1].plot(xx,np.exp(-xx),'k--',label='理论指数相关',lw=1)
    axs[1].axhline(math.exp(-1),color='.65',ls=':',lw=1)
    axs[1].axvline(1,color='.65',ls=':',lw=1)
    axs[0].set(xlabel='时间 / s',ylabel='幅值 / mV',title='(a) 单条样本函数',xlim=(0,20))
    axs[1].set(xlabel='时差 / s',ylabel='协方差 / σ²',title='(b) 平稳模型的相关性验证',xlim=(0,5),ylim=(-.03,1.05))
    for ax in axs:ax.legend(frameon=False);ax.grid(alpha=.16)
    finish(fig,'01_processes_and_acf.png')

    fig,ax=plt.subplots(figsize=(7.1,3.25),layout='constrained')
    rr=np.geomspace(.2,200,300)
    ax.loglog(rr,[continuous_variance(x) for x in rr],color='black',lw=1.7,label='连续时间精确理论')
    ax.loglog(rr,2/rr,color='.5',lw=1,ls='--',label='长记录近似 2/r')
    markers={.2:'o',1.:'s',4.:'^'}
    for model in ['gaussian','telegraph']:
        for ts in [.2,1.,4.]:
            rows=[r for r in means if r['model']==model and r['tau_s']==ts]
            ax.errorbar([r['ratio'] for r in rows],[r['mse'] for r in rows],
                        yerr=[1.96*r['mc_se'] for r in rows],fmt=markers[ts],
                        ms=4,capsize=2,lw=.7,color=COLORS[model],
                        markerfacecolor='none' if model=='telegraph' else COLORS[model],
                        label=f'{LABELS[model]}  τc={ts:g} s')
    ax.set(xlabel=r'$r=T/\tau_c$',ylabel='归一化均值 MSE',ylim=(.007,1.8),xlim=(.17,240))
    ax.legend(frameon=False,ncol=2,loc='lower left');ax.grid(which='both',alpha=.15)
    finish(fig,'02_mean_error_scaling.png')

    fig,axs=plt.subplots(1,2,figsize=(7.2,2.9),sharey=True,layout='constrained')
    for ax,model in zip(axs,['gaussian','telegraph']):
        rows=[r for r in tau if r['model']==model]
        xx=[r['ratio'] for r in rows]
        ax.fill_between(xx,[r['q10_tau_s'] for r in rows],[r['q90_tau_s'] for r in rows],
                        color=COLORS[model],alpha=.15,label='有效估计的10%至90%分位区间')
        ax.plot(xx,[r['median_tau_s'] for r in rows],'o-',color=COLORS[model],ms=4,label='有效估计的中位数')
        ax.axhline(1,color='black',ls='--',lw=1,label='真实相关时间 1 s')
        ax.set(xscale='log',xlabel=r'$T/\tau_c$',title=LABELS[model],ylim=(0,1.8),xlim=(1.7,230))
        ax.set_xticks([2,10,50,200],labels=['2','10','50','200']);ax.grid(alpha=.16)
        ax.legend(frameon=False,fontsize=7.6,loc='upper left')
    axs[0].set_ylabel('相关时间估计 / s')
    finish(fig,'03_correlation_time_estimation.png')

    fig,ax=plt.subplots(figsize=(7.1,3.1),layout='constrained')
    for model,marker in [('gaussian','o'),('telegraph','s')]:
        rows=[r for r in sampling if r['model']==model]
        ax.plot([r['N'] for r in rows],[r['rmse'] for r in rows],marker+'-',
                color=COLORS[model],ms=4,label=LABELS[model])
    rows=[r for r in sampling if r['model']=='gaussian']
    ax.plot([r['N'] for r in rows],[math.sqrt(r['theory_discrete']) for r in rows],
            'k--',lw=1.1,label='精确离散理论')
    ax.axhline(math.sqrt(.095),color='.45',ls=':',lw=1.3,label='连续时间极限 0.3082')
    xx=np.geomspace(4,2000,200)
    ax.plot(xx,1/np.sqrt(xx),ls='-.',color='.65',lw=1,label='误作独立时的 1/√N')
    ax.set(xscale='log',xlabel='样本数 N  固定观测20秒',ylabel='均值 RMSE / σ',ylim=(0,.56))
    ax.legend(frameon=False,ncol=2,loc='upper right');ax.grid(alpha=.16)
    finish(fig,'04_sampling_density.png')

    samples=np.load(DATA/'mean_samples.npz')
    fig,axs=plt.subplots(1,2,figsize=(7.2,2.6),layout='constrained')
    for ax,r,bins in zip(axs,[1,200],[np.linspace(-3,3,51),np.linspace(-.4,.4,41)]):
        for model in ['gaussian','telegraph']:
            vals=samples[f'{model}_tau1_r{r}']
            weights=np.full(len(vals),1/len(vals))
            ax.hist(vals,bins=bins,weights=weights,histtype='step',lw=1.5,
                    color=COLORS[model],label=LABELS[model])
        ax.set(xlabel='样本均值 / σ',ylabel='每个区间的频率',title=fr'$T/\tau_c={r}$')
        ax.legend(frameon=False);ax.grid(alpha=.15)
    finish(fig,'05_sample_mean_distributions.png')
    print('Created five scientific figures in',FIG)


if __name__=='__main__':main()
