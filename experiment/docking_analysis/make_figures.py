"""Figures of fixed-cutoff sensitivity and disjoint cohort comparisons."""
from analyze import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

COLORS={'primary':'#0072B2','similarity_only':'#D55E00'}
LABELS={'primary':'Activity-selected','similarity_only':'Similarity-only control'}
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False})

def export(fig,name):
    fig.savefig(BASE/'figures'/(name+'.png'),dpi=240,bbox_inches='tight',facecolor='white')
    fig.savefig(BASE/'figures'/(name+'.pdf'),bbox_inches='tight',facecolor='white');plt.close(fig)

def ecdf(ax,groups,column):
    for label,sub in groups.items():
        values=np.sort(sub[column].to_numpy())
        ax.plot(values,np.arange(1,len(values)+1)/len(values),color=COLORS[label],lw=1.8,
            label=f'{LABELS[label]} (n={len(values):,})')
    ax.set_ylim(0,1);ax.set_ylabel('Cumulative fraction');ax.grid(alpha=.15)
    ax.set_xlabel('Affinity (kcal/mol; lower preferred)' if column=='affinity' else 'CNNaffinity (predicted pK; higher preferred)')
    ax.legend(frameon=False,fontsize=8,loc='lower right')

def main():
    frames={c:pd.read_parquet(BASE/('selected_poses_'+tag(c)+'.parquet')) for c in CUTOFFS}
    fig,axes=plt.subplots(4,2,figsize=(12,14),layout='constrained')
    for row,(c,frame) in enumerate(frames.items()):
        for col,score in enumerate(['affinity','CNNaffinity']):
            ax=axes[row,col];ecdf(ax,cohort(frame),score)
            ax.set_title(f'CNNscore >= {c}: {score}')
    fig.suptitle('Activity-selected candidates vs similarity-only controls\n'
        'Per molecule: lowest affinity among poses passing confidence gate; unique structures, disjoint cohorts',fontsize=12)
    export(fig,'cohort_distributions_four_cutoffs')
    poses=pd.read_parquet(DOCK/'all_pose_metrics.parquet')
    units=pd.read_parquet(DOCK/'unit_results.parquet').drop(columns=['affinity','CNNscore','CNNaffinity'])
    unfiltered=choose_pose(poses).merge(units,on='dock_id',validate='one_to_one')
    fig,axes=plt.subplots(1,2,figsize=(12,4.6),layout='constrained')
    for ax,score in zip(axes,['affinity','CNNaffinity']):ecdf(ax,cohort(unfiltered),score);ax.set_title(score)
    fig.suptitle('No confidence filter: best affinity among nine saved poses\nActivity-selected n=14,166 vs similarity-only n=2,110 unique structures',fontsize=12)
    export(fig,'cohort_distributions_unfiltered')
    correlations=pd.read_parquet(BASE/'score_correlations.parquet').set_index('selection')
    fig,axes=plt.subplots(2,2,figsize=(11,9),layout='constrained')
    for ax,(c,frame) in zip(axes.flat,frames.items()):
        img=ax.hexbin(frame.affinity,frame.CNNaffinity,gridsize=45,mincnt=1,bins='log',cmap='viridis')
        rho=correlations.loc['CNNscore_ge_'+str(c),'spearman_affinity_CNNaffinity']
        ax.set(xlabel='Affinity (kcal/mol)',ylabel='CNNaffinity (predicted pK)',title=f'CNNscore >= {c}; n={len(frame):,}; Spearman rho={rho:.3f}')
        fig.colorbar(img,ax=ax,label='Unique structures (log scale)',shrink=.85)
    fig.suptitle('Binding-strength scores on the same selected pose\nNegative raw correlation is agreement because affinity is lower-preferred',fontsize=12)
    export(fig,'affinity_CNNaffinity_correlations')
    counts=pd.read_parquet(BASE/'CNNscore_cutoff_counts.parquet').set_index('cutoff').loc[CUTOFFS]
    overlap=pd.read_csv(BASE/'top200_overlap_matrix.csv',index_col=0).to_numpy(dtype=int)
    fig,axes=plt.subplots(1,2,figsize=(12,5),layout='constrained')
    x=np.arange(4)
    bars=axes[0].bar(x,counts.remaining_unique_structures,color='#0072B2',width=.65)
    axes[0].bar_label(bars,labels=[f'{n:,}\n({p:.1f}%)' for n,p in zip(counts.remaining_unique_structures,counts.percent_of_successful_structures)],padding=4,fontsize=10)
    axes[0].set_xticks(x,labels=[str(c) for c in CUTOFFS]);axes[0].set(xlabel='Minimum eligible CNNscore',ylabel='Unique molecules with >=1 eligible pose',ylim=(0,16276),title='Remaining from 16,276 successful structures')
    im=axes[1].imshow(overlap,cmap='Blues',vmin=0,vmax=200)
    axes[1].set_xticks(x,labels=[str(c) for c in CUTOFFS]);axes[1].set_yticks(x,labels=[str(c) for c in CUTOFFS]);axes[1].set(xlabel='CNNscore cutoff',ylabel='CNNscore cutoff',title='Top-200 overlap (unique structures)')
    for i,j in itertools.product(range(4),repeat=2):
        axes[1].text(j,i,f'{overlap[i,j]}\n{overlap[i,j]/2:.1f}%',ha='center',va='center',color='white' if overlap[i,j]>140 else 'black')
    fig.colorbar(im,ax=axes[1],label='Common structures',shrink=.8)
    fig.suptitle('Exploratory cutoff sensitivity: no final candidates selected',fontsize=12)
    export(fig,'cutoff_retention_and_top200_overlap')
    print('FIGURES_COMPLETE',flush=True)

if __name__=='__main__':main()
