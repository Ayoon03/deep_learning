"""Validate final candidates, original pose bytes, contacts, figure exports and report links."""
from pathlib import Path
import sys,gzip,hashlib,json,re,io
B=Path(__file__).resolve().parent
sys.path.insert(0,str(B/'_vendor'))
sys.path.insert(0,str(B.parent/'final_candidates'))
import numpy as np,pandas as pd
from rdkit import Chem,rdBase
from scipy.spatial import cKDTree
from pypdf import PdfReader
from PIL import Image
from select_candidates import receptor_atoms

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def records(path):
    buf=[]
    with gzip.open(path,'rb') as f:
        for line in f:
            buf.append(line)
            if line.strip()==b'$$$$':yield b''.join(buf);buf=[]
    assert not b''.join(buf).strip()

def main():
    c=pd.read_parquet(B/'final_candidates_5.parquet')
    s=pd.read_parquet(B/'sensitivity_strict_4.parquet')
    p=json.loads((B/'selection_policy.json').read_text(encoding='utf-8'))
    audit=json.loads((B/'finalization_audit.json').read_text(encoding='utf-8'))
    manifest=pd.read_parquet(B/'pose_manifest.parquet')
    assert c.candidate_label.tolist()==['A01','A07','A09','A10','B10']
    assert c.final_selection_confirmed.all() and p['status']=='confirmed_by_user'
    assert set(s.dock_id)<set(c.dock_id) and len(s)==4
    assert set(c.dock_id)-set(s.dock_id)==set(c.loc[c.candidate_label=='A07','dock_id'])
    assert c.membership_group.value_counts().to_dict()=={'both':4,'activity_only':1}
    assert (c.CNNscore>=.8).all() and (c.ligand_efficiency_docking>=.30).all()
    assert (c.professor_pred_logS_recomputed>=p['solubility_logS_threshold']).all()
    ep=pd.read_parquet(B/'final_5_ADMET_all_endpoint_decisions.parquet')
    assert len(ep)==300 and ep[ep.level=='normal'].passed.all()
    fail=ep[(ep.level=='strict')&(~ep.passed)]
    assert set(fail.candidate_label)=={'A07'} and set(fail.endpoint)=={'ClinTox','DILI','SR-ATAD5'}
    source_unchanged={path:sha(B.parent.parent/path)==h for path,h in audit['source_sha256'].items()}
    assert all(source_unchanged.values())
    all45=list(records(B/'poses/final_5_all_45_poses.sdf.gz'));chosen5=list(records(B/'poses/final_5_selected_poses.sdf.gz'))
    assert len(all45)==45 and len(chosen5)==5 and len(manifest)==45
    for r in manifest.itertuples():
        data=all45[r.all_45_record_index]
        assert hashlib.sha256(data).hexdigest()==r.record_sha256
        with rdBase.BlockLogs():mol=next(Chem.ForwardSDMolSupplier(io.BytesIO(data),removeHs=False,sanitize=False))
        assert mol.GetProp('_Name')==r.dock_id
        for prop,col in [('minimizedAffinity','affinity'),('CNNscore','CNNscore'),('CNNaffinity','CNNaffinity')]:assert abs(float(mol.GetProp(prop))-getattr(r,col))<1e-7
    for r,data in zip(c.itertuples(),chosen5):
        m=manifest[(manifest.dock_id==r.dock_id)&manifest.selected_for_final_table]
        assert len(m)==1 and hashlib.sha256(data).hexdigest()==m.record_sha256.iloc[0]
        eligible=manifest[(manifest.dock_id==r.dock_id)&(manifest.CNNscore>=.8)]
        assert abs(eligible.affinity.min()-r.affinity)<1e-10

    # Independently derive every contacting residue from actual gzip ligand coordinates.
    rec=receptor_atoms();recxyz=rec[['x','y','z']].to_numpy();tree=cKDTree(recxyz)
    contact=pd.read_parquet(B/'residue_contacts_5A.parquet')
    view=json.loads((B/'viewer_data_5.json').read_text(encoding='utf-8'))
    for r,data in zip(c.itertuples(),chosen5):
        with rdBase.BlockLogs():mol=next(Chem.ForwardSDMolSupplier(io.BytesIO(data),removeHs=False,sanitize=False))
        heavy=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()>1]
        coords=mol.GetConformer().GetPositions()[heavy]
        hit={i for hits in tree.query_ball_point(coords,5.0) for i in hits}
        expected=set(rec.iloc[list(hit)].residue_id)
        saved=contact[contact.candidate_label==r.candidate_label]
        assert expected==set(saved.residue_id)
        for row in saved.itertuples():
            xyz=rec.loc[rec.residue_id==row.residue_id,['x','y','z']].to_numpy()
            dist=np.linalg.norm(coords[:,None,:]-xyz[None,:,:],axis=2).min()
            assert abs(dist-row.min_distance_A)<1e-10
        d=next(d for d in view if d['label']==r.candidate_label)
        with rdBase.BlockLogs():v=Chem.MolFromMolBlock(d['sdf'],sanitize=False,removeHs=False)
        assert np.array_equal(v.GetConformer().GetPositions(),mol.GetConformer().GetPositions())
    f=pd.read_parquet(B/'final_funnel.parquet').set_index('stage_id')
    n=f.n.to_dict()
    assert n['input']==2897819 and n['input']-15==n['valid'] and n['valid']-165==n['source_unique']
    assert n['source_unique']-395727==n['ro5']==2501912
    assert n['organic']+n['control']-2855==n['union']==16467
    assert n['union']-188==n['parent_unique'] and n['parent_unique']-3==n['docked']
    assert [n[k] for k in ['review20','sol','admet_normal','pains','final']]==[20,13,6,5,5]
    assert f[['threshold','basis_and_limit','source']].notna().all().all()
    figure=json.loads((B/'figure_export_manifest.json').read_text(encoding='utf-8'))
    for item in figure['files']:
        path=B/item['file'];assert sha(path)==item['sha256']
        if path.suffix=='.pdf':
            pdf=PdfReader(path)
            for page in pdf.pages:assert abs(float(page.mediabox.width)*25.4/72-160)<.05
        elif path.suffix=='.png':
            with Image.open(path) as im:assert im.mode=='RGB' and all(abs(x-600)<.1 for x in im.info['dpi'])
    pdf=PdfReader(B/'figures/final_5_structures_160mm.pdf')
    pdftext=pdf.pages[0].extract_text()
    assert all(label in pdftext for label in c.candidate_label)
    assert len(PdfReader(B/'figures/final_5_pocket_contacts_160mm.pdf').pages)==5
    links=[]
    for name in ['README.md','final_funnel.md','figure_captions.md','index.html']:
        text=(B/name).read_text(encoding='utf-8')
        targets=re.findall(r'(?:href|src)="([^"]+)"',text) if name.endswith('.html') else re.findall(r'\]\(([^)]+)\)',text)
        for target in targets:
            if target.startswith(('http:','https:','#')):continue
            if target=='validation.json':continue
            assert (B/target).exists(),(name,target)
            links.append(target)
    compression=json.loads((B/'pose_compression_audit.json').read_text(encoding='utf-8'))
    for rec in compression['final_archives']+compression['historical_20_archives']:
        path=B.parent.parent/rec['path'];assert sha(path)==rec['gzip_sha256']
        assert hashlib.sha256(gzip.decompress(path.read_bytes())).hexdigest()==rec['uncompressed_sha256']
    report=dict(passed=True,confirmed_final_n=5,sensitivity_n=4,all_30_ADMET_endpoints_pass_normal=True,
        strict_exclusion='A07: ClinTox, DILI, SR-ATAD5',source_hashes_unchanged=len(source_unchanged),
        selected_pose_records=5,all_pose_records=45,original_pose_bytes_verified=True,
        selected_poses_match_best_eligible_affinity=True,all_5_contact_sets_and_distances_independently_recomputed=True,
        view_coordinates_equal_archived_pose_coordinates=True,funnel_arithmetic_verified=True,
        figure_files_verified=len(figure['files']),PNG_dpi=600,PDF_width_mm=160,structure_PDF_all_labels_present=True,
        local_report_links_checked=len(links),gzip_roundtrips_verified=len(compression['final_archives'])+len(compression['historical_20_archives']))
    (B/'validation.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(report,ensure_ascii=False))

if __name__=='__main__':main()
