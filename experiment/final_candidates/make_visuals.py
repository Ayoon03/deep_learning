"""Truthful depictions and geometric contact views of the selected saved poses."""
from select_candidates import *
import io, html, base64
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from rdkit.Chem import Draw, rdDepictor

COLORS={'C':'#008B75','N':'#3366CC','O':'#D94841','S':'#D9A300','F':'#00A875',
        'Cl':'#00A875','Br':'#8C4634','I':'#7F3FBF','P':'#E38B19'}

def depict(frame):
    mols=[];legends=[]
    for r in frame.itertuples():
        mol=Chem.MolFromSmiles(r.model_smiles);assert mol is not None
        rdDepictor.Compute2DCoords(mol)
        legend=f'{r.candidate_label}  {r.chembl_id}\nAffinity {r.affinity:.3f} | CNNscore {r.CNNscore:.3f} | CNNaff {r.CNNaffinity:.3f}\nTmax {r.max_tanimoto_jh2_447:.3f} | logS {r.pred_logS_professor_log10_mol_L:.2f}'
        mols.append(mol);legends.append(legend)
        for fmt in ['png','svg']:
            drawer=Draw.MolDraw2DCairo(800,560) if fmt=='png' else Draw.MolDraw2DSVG(800,560)
            drawer.drawOptions().legendFontSize=22
            drawer.drawOptions().legendFraction=.19
            drawer.DrawMolecule(mol,legend=legend);drawer.FinishDrawing()
            output=drawer.GetDrawingText()
            path=BASE/'structures'/f'{r.candidate_label}_{r.chembl_id}.{fmt}'
            if fmt=='png':path.write_bytes(output)
            else:path.write_text(output,encoding='utf-8')
    for track in ['A','B']:
        ix=np.flatnonzero((frame.selection_track==track).to_numpy())
        opts=Draw.MolDrawOptions();opts.legendFontSize=21;opts.legendFraction=.21
        for svg in [False,True]:
            drawing=Draw.MolsToGridImage([mols[i] for i in ix],molsPerRow=2,subImgSize=(680,460),
                legends=[legends[i] for i in ix],drawOptions=opts,useSVG=svg)
            path=BASE/'figures'/f'{track}_structures_10.{"svg" if svg else "png"}'
            if svg:path.write_text(drawing,encoding='utf-8')
            else:drawing.save(path)

def pocket_figures(frame,contacts,viewdata):
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    rec=receptor_atoms();rec_xyz=rec[['x','y','z']].to_numpy()
    with rdBase.BlockLogs(): rec_mol=Chem.MolFromPDBBlock(RECEPTOR.read_text(),sanitize=False,removeHs=False)
    rec_lookup={int(r.serial):i for i,r in enumerate(rec.itertuples())}
    rec_bonds=[]
    for bond in rec_mol.GetBonds():
        aa=rec_mol.GetAtomWithIdx(bond.GetBeginAtomIdx());bb=rec_mol.GetAtomWithIdx(bond.GetEndAtomIdx())
        a=aa.GetPDBResidueInfo().GetSerialNumber();b=bb.GetPDBResidueInfo().GetSerialNumber()
        if a in rec_lookup and b in rec_lookup: rec_bonds.append((rec_lookup[a],rec_lookup[b]))
    with PdfPages(BASE/'figures/all_20_pocket_contacts.pdf') as pdf:
        for r,data in zip(frame.itertuples(),viewdata):
            assert data['label']==r.candidate_label
            c=contacts[contacts.candidate_label==r.candidate_label].sort_values('min_distance_A')
            with rdBase.BlockLogs(): mol=Chem.MolFromMolBlock(data['sdf'],sanitize=False,removeHs=False)
            coords=mol.GetConformer().GetPositions();heavy=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()>1]
            ix=set(rec.index[rec.residue_id.isin(c.residue_id)])
            fig=plt.figure(figsize=(14,8.8));gs=fig.add_gridspec(1,2,width_ratios=[1.35,1],wspace=.1)
            ax=fig.add_subplot(gs[0],projection='3d')
            for a,b in rec_bonds:
                if a in ix and b in ix:
                    p=rec_xyz[[a,b]];ax.plot(*p.T,color='#A6ADB4',lw=1.1,alpha=.65)
            for bond in mol.GetBonds():
                a,b=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
                if a not in heavy or b not in heavy: continue
                midpoint=(coords[a]+coords[b])/2
                for idx in [a,b]:
                    p=np.asarray([coords[idx],midpoint]);ax.plot(*p.T,color=COLORS.get(mol.GetAtomWithIdx(idx).GetSymbol(),'#555555'),lw=3.2)
            ax.scatter(*coords[heavy].T,s=22,c=[COLORS.get(mol.GetAtomWithIdx(a).GetSymbol(),'#555555') for a in heavy],depthshade=False)
            for co in data['contacts']:
                points=np.asarray([co['ligand_xyz'],co['receptor_xyz']])
                ax.plot(*points.T,color='#D55E00',ls='--',lw=.7,alpha=.65)
            center=coords[heavy].mean(axis=0)
            allxyz=np.vstack([coords[heavy],rec_xyz[list(ix)]])
            half=max(np.abs(allxyz-center).max(axis=0))*1.08
            ax.set(xlim=(center[0]-half,center[0]+half),ylim=(center[1]-half,center[1]+half),zlim=(center[2]-half,center[2]+half),
                   xlabel='X (A)',ylabel='Y (A)',zlabel='Z (A)')
            # Face the ligand's least-variance axis so flat aromatic ligands are not edge-on.
            _,_,basis=np.linalg.svd(coords[heavy]-center,full_matrices=False)
            sight=basis[-1]+.2*basis[0];sight=sight/np.linalg.norm(sight)
            ax.set_box_aspect([1,1,1]);ax.view_init(elev=np.degrees(np.arcsin(sight[2])),azim=np.degrees(np.arctan2(sight[1],sight[0])))
            ax.set_title('Saved docking pose and contacting residues\nOrange dashes: nearest atom pair per residue',fontsize=10)
            bx=fig.add_subplot(gs[1]);y=np.arange(len(c))
            cmap=plt.get_cmap('viridis_r');norm=Normalize(2,5)
            bx.barh(y,c.min_distance_A,color=cmap(norm(c.min_distance_A)),height=.72)
            bx.set_yticks(y,c.residue_id);bx.invert_yaxis();bx.set_xlim(0,5.5)
            for yi,d in zip(y,c.min_distance_A):bx.text(d+.04,yi,f'{d:.2f}',va='center',fontsize=8)
            bx.axvline(5,color='#333',ls=':',lw=1);bx.set_xlabel('Minimum heavy-atom distance (Angstrom)')
            bx.set_title(f'All {len(c)} residues with a contact <= 5 A',fontsize=10)
            fig.suptitle(f'{r.candidate_label} | {r.chembl_id} | {r.membership_group}\nAffinity {r.affinity:.3f} kcal/mol | CNNscore {r.CNNscore:.3f} | CNNaffinity {r.CNNaffinity:.3f}',fontsize=14,y=.975)
            fig.text(.5,.027,'Geometric proximity only; dashed lines do not assert hydrogen bonds or other interaction types. Receptor: 8S9A chain A.',ha='center',fontsize=9)
            fig.subplots_adjust(top=.86,bottom=.10,left=.02,right=.95)
            fig.savefig(BASE/'figures'/f'{r.candidate_label}_{r.chembl_id}_pocket.png',dpi=170)
            pdf.savefig(fig);plt.close(fig)
    # One common color scale makes residue contacts comparable across all 20 ligands.
    ordering=contacts[['residue_id','residue_number']].drop_duplicates().sort_values('residue_number').residue_id.tolist()
    pivot=contacts.pivot(index='candidate_label',columns='residue_id',values='min_distance_A').reindex(index=frame.candidate_label,columns=ordering)
    fig,ax=plt.subplots(figsize=(max(13,len(ordering)*.33),8.7))
    masked=np.ma.masked_invalid(pivot.to_numpy())
    cm=plt.get_cmap('viridis_r').copy();cm.set_bad('#F0F0F0')
    im=ax.imshow(masked,aspect='auto',cmap=cm,vmin=2,vmax=5)
    ax.set_xticks(np.arange(len(ordering)),ordering,rotation=70,ha='right',fontsize=8)
    ax.set_yticks(np.arange(len(frame)),frame.candidate_label+' '+frame.chembl_id,fontsize=9)
    ax.axhline(9.5,color='white',lw=3)
    ax.set_title('Selected candidates: minimum ligand-residue heavy-atom distance\nGray = no atom pair within 5 A; proximity does not establish a typed interaction',fontsize=13,pad=15)
    fig.colorbar(im,ax=ax,label='Minimum distance (Angstrom)',shrink=.8)
    fig.tight_layout();fig.savefig(BASE/'figures/all_20_residue_contact_heatmap.png',dpi=200)
    fig.savefig(BASE/'figures/all_20_residue_contact_heatmap.pdf');plt.close(fig)

def html_report(frame,contacts,viewdata):
    # All molecular coordinates/data are embedded. Only a local, hashed JS bundle is loaded.
    cards=[]
    for r in frame.itertuples():
        name=f'{r.candidate_label}_{r.chembl_id}'
        cards.append(f'<article><h3>{r.candidate_label} · {r.chembl_id}</h3><img src="structures/{name}.svg" alt="{r.chembl_id} 2D 구조"><p><button onclick="selectCandidate(\'{r.candidate_label}\')">3D 포켓 보기</button> <a href="figures/{name}_pocket.png">포켓 그림</a> · <a href="pockets/{name}_contacts.csv">접촉 잔기 CSV</a> · <a href="poses/{name}.sdf">선택 포즈 SDF</a></p></article>')
    labels={'candidate_label':'후보','chembl_id':'ChEMBL ID','affinity':'affinity ↓','CNNscore':'CNNscore','CNNaffinity':'CNNaffinity ↑',
            'membership_group':'집단','max_tanimoto_jh2_447':'최대 Tanimoto','pred_logS_professor_log10_mol_L':'예측 logS ↑'}
    tables=[]
    for track,title in [('A','A · 점수 우선: both 집단 상위 10개'),('B','B · 신규성 우선: 최대 Tanimoto < 0.4 상위 10개')]:
        sub=frame[frame.selection_track==track]
        table=sub[list(labels)].rename(columns=labels).to_html(index=False,float_format=lambda x:f'{x:.4f}',border=0)
        pc=['candidate_label','chembl_id']+[e+'_drugbank_approved_percentile' for e in ENDPOINTS]
        pn={'candidate_label':'후보','chembl_id':'ChEMBL ID'}
        for e in ENDPOINTS:pn[e+'_drugbank_approved_percentile']=e+(' ↓' if e in ['hERG','DILI','AMES','ClinTox','Pgp_Broccatelli','CYP3A4_Veith','CYP2D6_Veith'] else ' ↑')
        pct=sub[pc].rename(columns=pn).to_html(index=False,float_format=lambda x:f'{x:.1f}',border=0)
        tables.append(f'<h2>{title}</h2><div class="scroll">{table}</div><h3>주요 ADMET 백분위 · 승인 약물 2,579개 기준</h3><div class="scroll">{pct}</div>')
    template='''<!doctype html><html lang="ko"><head><meta charset="utf-8"><title>TYK2 최종 후보 A/B · 20개</title>
<meta name="viewport" content="width=device-width, initial-scale=1"><style>
body{font-family:"Malgun Gothic",Arial,sans-serif;margin:0;background:#f6f8fa;color:#203040}main{max-width:1500px;margin:auto;padding:24px}h1,h2,h3{color:#143c55}p{line-height:1.7}.note{background:#e7f3f5;border-left:5px solid #148a91;padding:14px 20px}.scroll{overflow:auto;background:white;border:1px solid #d7e1e7;margin:12px 0 24px}table{border-collapse:collapse;width:100%;font-size:13px;white-space:nowrap}th,td{padding:9px 11px;text-align:right;border-bottom:1px solid #e1e6eb}th{background:#e9f0f5}td:first-child,th:first-child{text-align:left}button,select{font:inherit;padding:8px;border:1px solid #a4b8c5;border-radius:5px;background:white;cursor:pointer}a{color:#006a9c}.controls{display:flex;gap:14px;align-items:center;flex-wrap:wrap;margin:14px 0}.viewerrow{display:grid;grid-template-columns:2fr 1fr;gap:12px}#viewer{height:620px;position:relative;background:white;border:1px solid #cad6df}#contactbox{max-height:620px;overflow:auto;background:white}.grid{display:grid;grid-template-columns:repeat(2,1fr);gap:18px}article{background:white;padding:14px;border:1px solid #d8e1e7;border-radius:8px}article img{width:100%;height:auto}#current{font-weight:bold}.muted{font-size:13px;color:#526472}@media(max-width:900px){.viewerrow,.grid{grid-template-columns:1fr}#viewer{height:450px}main{padding:12px}}</style>
<script src="assets/3Dmol-min.js"></script></head><body><main>
<h1>TYK2 JH2 · 두 갈래 최종 후보 20개</h1>
<p class="note">CNNscore ≥ 0.80인 저장 포즈 중 affinity 최저 포즈를 선택했습니다. A는 both 집단, B는 JH2 활성 447개와 최대 Tanimoto &lt; 0.4인 집단에서 각각 affinity 상위 10개입니다. 두 목록은 중복이 없습니다. 용해도·ADMET으로는 제외하지 않았습니다.</p>
<p>ADMET의 ↓는 낮은 백분위 선호, ↑는 높은 백분위 선호입니다. 백분위는 안전성 판정이나 실제 부작용 발생률이 아닙니다. 신규성은 이 참조 집합에 대한 구조 유사도 기준이며, 특허·문헌 신규성을 뜻하지 않습니다.</p>
__TABLES__
<h2 id="pocketsection">선택 포즈와 5 Å 포켓 잔기</h2>
<p>회전: 드래그 · 확대/축소: 휠. 회색 단백질, 초록색 탄소의 리간드, 주황 점선은 잔기별 가장 가까운 중원자 쌍입니다. 점선은 수소결합을 의미하지 않습니다. 좌표는 실제 선택된 도킹 포즈 그대로입니다.</p>
<div class="controls"><select id="candidate"></select><button id="reset">시점 초기화</button><label><input type="checkbox" id="lines" checked>접촉 거리선</label><label><input type="checkbox" id="labels">모든 잔기 이름</label></div>
<p id="current"></p><div class="viewerrow"><div id="viewer"></div><div id="contactbox"></div></div><p id="viewerStatus" class="muted"></p>
<h2>20개 구조와 개별 포켓 자료</h2><div class="grid">__CARDS__</div>
<h2>전체 자료</h2><p><a href="A_score_priority_top10.csv">A 전체 값 CSV</a> · <a href="B_novelty_priority_top10.csv">B 전체 값 CSV</a> · <a href="all_20_candidates.csv">20개 합본</a> · <a href="README.md">방법·출처 보고서</a> · <a href="figures/all_20_pocket_contacts.pdf">20쪽 포켓 PDF</a> · <a href="figures/all_20_residue_contact_heatmap.png">접촉 잔기 히트맵</a></p>
<p class="muted">3Dmol.js의 로컬 사본으로 표시합니다. 분자 좌표와 표는 이 문서에 포함되어 있으며, 외부 서버로 전송하지 않습니다.</p>
</main><script>
const DATA=__DATA__; const PROTEIN=__PROTEIN__; let viewer;
const select=document.getElementById('candidate');DATA.forEach((d,i)=>{let o=document.createElement('option');o.value=i;o.textContent=d.title;select.appendChild(o);});
function xyz(a){return {x:a[0],y:a[1],z:a[2]};}
function draw(){
const d=DATA[Number(select.value)];document.getElementById('current').textContent=d.title+' | affinity '+d.scores.affinity.toFixed(3)+' | CNNscore '+d.scores.CNNscore.toFixed(3)+' | CNNaffinity '+d.scores.CNNaffinity.toFixed(3);
document.getElementById('contactbox').innerHTML='<table><thead><tr><th>5 Å 이내 잔기</th><th>최단 거리 (Å)</th></tr></thead><tbody>'+d.contacts.map(c=>'<tr><td>'+c.residue_id+'</td><td>'+c.distance.toFixed(3)+'</td></tr>').join('')+'</tbody></table>';
if(!viewer)return;
try{viewer.clear();viewer.addModel(PROTEIN,'pdb');viewer.addModel(d.sdf,'sdf');
viewer.setStyle({model:0},{cartoon:{color:'#D0D5DB',opacity:.55}});
viewer.addStyle({model:0,chain:'A',resi:d.contacts.map(c=>c.resi)},{stick:{radius:.11,colorscheme:'grayCarbon'}});
viewer.setStyle({model:1,not:{elem:'H'}},{stick:{radius:.22,colorscheme:'greenCarbon'},sphere:{scale:.2,colorscheme:'greenCarbon'}});
d.contacts.forEach(c=>{if(document.getElementById('lines').checked)viewer.addLine({start:xyz(c.ligand_xyz),end:xyz(c.receptor_xyz),color:'#D55E00',dashed:true});if(document.getElementById('labels').checked)viewer.addLabel(c.residue_id,{position:xyz(c.receptor_xyz),backgroundColor:'white',backgroundOpacity:.75,fontColor:'#203040',fontSize:11,inFront:true});});
viewer.zoomTo({model:1});viewer.zoom(.72);viewer.render();document.getElementById('viewerStatus').textContent='로컬 3D 뷰어 준비됨 · '+d.contacts.length+'개 접촉 잔기';document.body.dataset.viewerReady='true';
}catch(e){document.getElementById('viewerStatus').textContent='3D 표시 오류: '+e.message+' · 아래 개별 포켓 그림/PDF를 이용하세요.';document.body.dataset.viewerReady='error';console.error(e);}}
function selectCandidate(label){select.value=DATA.findIndex(d=>d.label===label);draw();document.getElementById('pocketsection').scrollIntoView({behavior:'smooth'});}
select.onchange=draw;document.getElementById('lines').onchange=draw;document.getElementById('labels').onchange=draw;document.getElementById('reset').onclick=draw;
try{viewer=$3Dmol.createViewer(document.getElementById('viewer'),{backgroundColor:'white'});}catch(e){document.getElementById('viewerStatus').textContent='WebGL을 사용할 수 없습니다. 개별 포켓 그림/PDF를 이용하세요.';}
draw();window.addEventListener('resize',()=>{if(viewer){viewer.resize();viewer.render();}});
</script></body></html>'''
    output=template.replace('__TABLES__','\n'.join(tables)).replace('__CARDS__','\n'.join(cards)).replace('__DATA__',json.dumps(viewdata,ensure_ascii=False).replace('</','<\\/')).replace('__PROTEIN__',json.dumps(RECEPTOR.read_text()).replace('</','<\\/'))
    (BASE/'index.html').write_text(output,encoding='utf-8')

def main():
    frame=pd.read_parquet(BASE/'all_20_candidates.parquet')
    contacts=pd.read_parquet(BASE/'residue_contacts_5A.parquet')
    viewdata=json.loads((BASE/'viewer_data.json').read_text(encoding='utf-8'))
    depict(frame);print('2D structure PNG/SVG grids and individual files done',flush=True)
    pocket_figures(frame,contacts,viewdata);print('20 pocket PNGs, 20-page PDF and contact heatmap done',flush=True)
    html_report(frame,contacts,viewdata);print('Local interactive report created',flush=True)

if __name__=='__main__':main()
