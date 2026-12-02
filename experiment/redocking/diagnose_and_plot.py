"""Analyze already generated poses; no new docking or rescoring is performed."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from redock_zsb import read_sdf,write,BASE,RECEPTOR

def pdb_atoms(path):
    rows=[]
    for line in path.read_text().splitlines():
        if line.startswith(('ATOM  ','HETATM')):
            rows.append(dict(chain=line[21],resnum=int(line[22:26]),resname=line[17:20].strip(),atom=line[12:16].strip(),
                element=line[76:78].strip(),xyz=np.array([float(line[30:38]),float(line[38:46]),float(line[46:54])])))
    return rows

def plot_overlay(reference,poses,titles,stem):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    plt.rcParams.update({'font.family':'Malgun Gothic','font.size':10,'axes.unicode_minus':False,'pdf.fonttype':42})
    colors=['#0072B2','#D55E00','#009E73']
    box=json.loads((RECEPTOR/'docking_box.json').read_text(encoding='utf-8'))
    fig=plt.figure(figsize=(6*len(poses),5.8),layout='constrained')
    for i,(pose,title) in enumerate(zip(poses,titles),1):
        ax=fig.add_subplot(1,len(poses),i,projection='3d')
        for mol,color,alpha,width in [(reference,'#777777',.55,2.4),(pose,colors[(i-1)%3],.95,1.8)]:
            xyz=mol.GetConformer().GetPositions()
            for bond in mol.GetBonds():
                pair=xyz[[bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()]]
                ax.plot(pair[:,0],pair[:,1],pair[:,2],color=color,alpha=alpha,lw=width)
            hetero=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()!=6]
            ax.scatter(xyz[hetero,0],xyz[hetero,1],xyz[hetero,2],color=color,s=15,alpha=alpha)
        center=np.asarray(box['center']);half=np.asarray(box['size'])/2
        ax.set(xlim=(center[0]-half[0],center[0]+half[0]),ylim=(center[1]-half[1],center[1]+half[1]),
            zlim=(center[2]-half[2],center[2]+half[2]),xlabel='X (Å)',ylabel='Y (Å)',zlabel='Z (Å)',title=title)
        ax.set_box_aspect((1,1,1));ax.view_init(elev=22,azim=-62)
        ax.legend(handles=[Line2D([0],[0],color='#777777',lw=2,label='결정 구조 ZSB'),
            Line2D([0],[0],color=colors[(i-1)%3],lw=2,label='도킹 포즈')],loc='upper left',fontsize=9)
    fig.suptitle('8S9A ZSB 겹침 — 단백질 좌표계 유지, 리간드 재정렬 없음',fontsize=14)
    fig.savefig(BASE/(stem+'.png'),dpi=200);fig.savefig(BASE/(stem+'.pdf'));plt.close(fig)

def main():
    reference=Chem.RemoveHs(read_sdf(RECEPTOR/'8S9A_ZSB_A901.sdf')[0])
    refxyz=reference.GetConformer().GetPositions().copy()
    metrics=pd.read_csv(BASE/'all_pose_metrics.tsv',sep='\t')
    result=json.loads((BASE/'redocking_results.json').read_text(encoding='utf-8'))
    poses={label:[Chem.RemoveHs(m) for m in read_sdf(BASE/(label+'_poses.sdf'))] for label in metrics.label.unique()}
    # A minimal geometry check proves that the evaluation handles atom permutation but not rigid translations.
    reordered=Chem.RenumberAtoms(reference,list(reversed(range(reference.GetNumAtoms()))))
    permutation_rms=float(rdMolAlign.CalcRMS(reordered,reference))
    translated=Chem.Mol(reference)
    for i,point in enumerate(refxyz):translated.GetConformer().SetAtomPosition(i,point+[10,0,0])
    translated_rms=float(rdMolAlign.CalcRMS(translated,reference))
    assert permutation_rms<1e-8 and abs(translated_rms-10)<1e-6
    box=json.loads((RECEPTOR/'docking_box.json').read_text(encoding='utf-8'));center=np.array(box['center']);half=np.array(box['size'])/2
    rows=[]
    for label,group in metrics.groupby('label',sort=False):
        for column,ascending in [('RMSD_A',True),('affinity_kcal_mol',True),('CNNaffinity',False)]:
            best=group.sort_values(column,ascending=ascending).iloc[0]
            rows.append(dict(label=label,diagnostic_ranking=column,original_CNN_rank=int(best['rank']),RMSD_A=float(best.RMSD_A),
                affinity_kcal_mol=float(best.affinity_kcal_mol),CNNscore=float(best.CNNscore)))
    pd.DataFrame(rows).to_csv(BASE/'existing_pose_ranking_diagnostics.tsv',sep='\t',index=False,encoding='utf-8-sig')
    differences=[float(np.max(abs(a.GetConformer().GetPositions()-b.GetConformer().GetPositions()))) for a,b in zip(poses['AMBER'],poses['standard_HIS'])]
    original=pdb_atoms(RECEPTOR/'8S9A_A_receptor.pdb');hydrogenated=pdb_atoms(RECEPTOR/'8S9A_A_receptor_h.pdb')
    origmap={(a['chain'],a['resnum'],a['atom']):a for a in original if a['element']!='H'}
    heavy=[a for a in hydrogenated if a['element']!='H'];changed=[]
    for a in heavy:
        old=origmap.get((a['chain'],a['resnum'],a['atom']))
        if old is not None:
            displacement=float(np.linalg.norm(a['xyz']-old['xyz']))
            if displacement>1e-5:
                changed.append(dict(chain=a['chain'],residue=a['resnum'],atom=a['atom'],displacement_A=displacement,
                    min_distance_to_crystal_ligand_A=float(cdist(a['xyz'][None],refxyz).min())))
    pd.DataFrame(changed).to_csv(BASE/'receptor_heavy_atom_changes.tsv',sep='\t',index=False,encoding='utf-8-sig')
    bounds=[]
    for label,mols in poses.items():
        for i,m in enumerate(mols,1):
            xyz=m.GetConformer().GetPositions()
            minimum=float(np.minimum(xyz-(center-half),(center+half)-xyz).min())
            bounds.append(dict(label=label,rank=i,minimum_heavy_atom_box_margin_A=minimum,all_heavy_atom_centers_in_box=minimum>=0))
    pd.DataFrame(bounds).to_csv(BASE/'pose_box_containment.tsv',sep='\t',index=False,encoding='utf-8-sig')
    diagnostic=dict(confirmed_findings=[
        'Both hydrogenated receptors generated a near-crystal pose at original CNN rank 2 (RMSD 0.7218 A), but CNNscore promoted a different pose to rank 1 (7.4511 A)',
        'AMBER and standard-HIS results are numerically identical across all 9 poses; histidine naming is not supported as the cause of this failure',
        'The near-crystal rank-2 pose has the best empirical affinity and best CNNaffinity among the already generated 9 hydrogenated poses',
        'Successful no-H top pose and near-native hydrogenated pose demonstrate that the current box can access the crystal binding geometry'],
        interpretation='Observed top-1 failure is primarily pose ranking in this run, not failure to sample any near-native pose. The exact contribution of protonation and atom typing requires a separate controlled follow-up; not established here.',
        AMBER_vs_standard_max_coordinate_difference_A=max(differences),
        crystal_box_margins_per_axis_A=np.minimum(refxyz.min(axis=0)-(center-half),(center+half)-refxyz.max(axis=0)).tolist(),
        changed_heavy_atoms=len(changed),changed_heavy_atoms_within_5A_of_crystal=sum(r['min_distance_to_crystal_ligand_A']<=5 for r in changed),
        RMSD_method='RDKit CalcRMS, heavy atoms, molecular symmetry, maxMatches=1e6; no rigid alignment',
        RMSD_self_checks=dict(atom_permutation_RMSD=permutation_rms,translation_10A_RMSD=translated_rms),
        stopped_on_gate=True,candidate_benchmark_dockings=0,full_candidate_dockings=0,
        benchmark_status='Not run: user stop criterion triggered (top-1 RMSD >3 A for two receptors)',
        current_setting_validated_receptor='8S9A_A_receptor.pdb',
        selection_scope='Only receptor meeting the requested top-1 success criterion under this fixed seed/scoring setup; not proof of superior protonation chemistry',
        recommended_followup='Review ranking on existing poses first; do not silently change the primary top-1 result or launch additional docking',
        input_outside_box_warning='Fresh ligand is near the origin, deliberately not aligned to crystal. All three docking logs mention initial input outside box. This does not describe final-pose containment; final poses are checked separately.')
    assert np.array_equal(reference.GetConformer().GetPositions(),refxyz)
    write(BASE/'failure_diagnosis.json',diagnostic)
    write(BASE/'benchmark_status.json',dict(status='stopped_by_user_RMSD_gate',requested_molecules=100,
        CNN_none_mean_seconds=None,CNN_rescore_mean_seconds=None,actual_benchmark_molecules=0,
        reason='Two receptor top-1 RMSDs exceed 3 A; no speed benchmarking or full screening was started'))
    plot_overlay(reference,[poses['no_hydrogens'][0],poses['AMBER'][0],poses['standard_HIS'][0]],
        ['수소 없음 · 1순위\nRMSD 0.77 Å — 성공','AMBER 수소 · 1순위\nRMSD 7.45 Å — 실패','표준 HIS 수소 · 1순위\nRMSD 7.45 Å — 실패'], 'top1_pose_overlay')
    plot_overlay(reference,[poses['standard_HIS'][0],poses['standard_HIS'][1]],
        ['표준 HIS · CNN 1순위\nRMSD 7.45 Å, CNNscore 0.8409','표준 HIS · CNN 2순위\nRMSD 0.72 Å, CNNscore 0.8099'],'hydrogenated_rank1_vs_rank2')
    print(json.dumps(diagnostic,ensure_ascii=False),flush=True)

if __name__=='__main__':main()
