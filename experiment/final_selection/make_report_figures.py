"""True molecular structures and saved-pose contact figures at specified report dimensions."""
from pathlib import Path
import sys,io,json,hashlib,math,xml.etree.ElementTree as ET,importlib.metadata
B=Path(__file__).resolve().parent
sys.path.insert(0,str(B/'_vendor'))
sys.path.insert(0,str(B.parent/'final_candidates'))
import numpy as np,pandas as pd
from rdkit import Chem,rdBase
from rdkit.Chem import rdDepictor,Draw
from PIL import Image,ImageDraw,ImageFont
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import Normalize
from svglib.svglib import svg2rlg
from reportlab.graphics import renderPDF
from pypdf import PdfReader
from select_candidates import receptor_atoms,RECEPTOR

DPI=600
PT_PER_MM=72/25.4
PX_PER_PT=DPI/72
SVG='http://www.w3.org/2000/svg'
ET.register_namespace('',SVG)
COLORS={'C':'#00806b','N':'#2458b8','O':'#d13d32','S':'#927100','F':'#00834a','Cl':'#00834a','Br':'#884528','P':'#bf6b00'}
manifest=[]

def sha(path):return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def register(path,width,height,description):
    meta=dict(file=str(path.relative_to(B)).replace('\\','/'),width_mm=width,height_mm=height,description=description,sha256=sha(path))
    if path.suffix=='.png':
        with Image.open(path) as im:
            meta.update(pixels=list(im.size),dpi=list(im.info.get('dpi',[])),mode=im.mode)
            assert abs(im.width/600*25.4-width)<.06 and abs(im.height/600*25.4-height)<.06
    elif path.suffix=='.pdf':
        pdf=PdfReader(path);meta['pages']=len(pdf.pages)
        dims=[[float(p.mediabox.width)/PT_PER_MM,float(p.mediabox.height)/PT_PER_MM] for p in pdf.pages]
        meta['measured_page_mm']=dims
        assert all(abs(w-width)<.05 and abs(h-height)<.05 for w,h in dims)
    manifest.append(meta)

def svg_text(parent,text,x,y,size=11,weight='normal',color='#1c2936'):
    t=ET.SubElement(parent,f'{{{SVG}}}text',x=str(x),y=str(y),fill=color,
        attrib={'font-family':'Arial,Helvetica,sans-serif','font-size':str(size),'font-weight':weight})
    t.text=text

def molecule_drawing(mol,w,h,scale=1,png=False):
    d=Draw.MolDraw2DCairo(round(w*scale),round(h*scale)) if png else Draw.MolDraw2DSVG(round(w),round(h))
    o=d.drawOptions();o.fixedFontSize=round(9*scale);o.fixedBondLength=12*scale;o.bondLineWidth=.85*scale;o.padding=.04
    o.fontFile='C:/Windows/Fonts/arial.ttf'
    d.DrawMolecule(mol);d.FinishDrawing();return d.GetDrawingText()

def structures(frame):
    width_mm,height_mm=160,200;w=width_mm*PT_PER_MM;h=height_mm*PT_PER_MM
    svg=ET.Element(f'{{{SVG}}}svg',width=f'{width_mm}mm',height=f'{height_mm}mm',viewBox=f'0 0 {w} {h}')
    ET.SubElement(svg,f'{{{SVG}}}rect',width=str(w),height=str(h),fill='white')
    svg_text(svg,'Final five candidates',8,15,11,'bold')
    canvas=Image.new('RGB',(round(w*PX_PER_PT),round(h*PX_PER_PT)),'white');pen=ImageDraw.Draw(canvas)
    fonts={n:ImageFont.truetype('C:/Windows/Fonts/arial.ttf',round(n*PX_PER_PT)) for n in [9,10,11]}
    def raster_text(txt,x,y,n=11):pen.text((x*PX_PER_PT,y*PX_PER_PT),txt,font=fonts[n],fill='#1c2936',anchor='ls')
    raster_text('Final five candidates',8,15)
    cellw=(w-14)/2;cellh=(h-28)/3
    for i,r in enumerate(frame.itertuples()):
        x=5+(i%2)*(cellw+4);y=27+(i//2)*cellh
        mol=Chem.MolFromSmiles(r.model_smiles);assert mol is not None
        rdDepictor.Compute2DCoords(mol)
        title=f'{r.candidate_label}  {r.chembl_id}'
        svg_text(svg,title,x+2,y+10,10,'bold');raster_text(title,x+2,y+10,10)
        mh=cellh-40
        drawing=ET.fromstring(molecule_drawing(mol,cellw,mh));drawing.set('x',str(x));drawing.set('y',str(y+15))
        drawing.set('width',str(cellw));drawing.set('height',str(mh));svg.append(drawing)
        raster=Image.open(io.BytesIO(molecule_drawing(mol,cellw,mh,PX_PER_PT,True))).convert('RGB')
        canvas.paste(raster,(round(x*PX_PER_PT),round((y+15)*PX_PER_PT)))
        line=f'{r.membership_group} | LE {r.ligand_efficiency_docking:.3f}'
        svg_text(svg,line,x+2,y+cellh-7,9);raster_text(line,x+2,y+cellh-7,9)
        # Standalone structure at the same native panel scale; vector original retained.
        individual=ET.Element(f'{{{SVG}}}svg',width=f'{cellw/PT_PER_MM}mm',height=f'{(mh+23)/PT_PER_MM}mm',viewBox=f'0 0 {cellw} {mh+23}')
        ET.SubElement(individual,f'{{{SVG}}}rect',width=str(cellw),height=str(mh+23),fill='white')
        svg_text(individual,title,2,12,10,'bold')
        dr=ET.fromstring(molecule_drawing(mol,cellw,mh));dr.set('y','20');individual.append(dr)
        path=B/'structures'/f'{r.candidate_label}_{r.chembl_id}.svg';path.write_text(ET.tostring(individual,encoding='unicode'),encoding='utf-8')
    lx=5+cellw+4;ly=27+2*cellh+35
    for j,line in enumerate(['Selection:','Solubility reference P25','ADMET: normal (75% target)','PAINS: no matches','Docking LE >= 0.30','A07: fails strict sensitivity','Original molecular structures']):
        svg_text(svg,line,lx+8,ly+17*j,9);raster_text(line,lx+8,ly+17*j,9)
    path=B/'figures/final_5_structures_160mm.svg';text=ET.tostring(svg,encoding='unicode');path.write_text(text,encoding='utf-8')
    register(path,width_mm,height_mm,'2D model SMILES; atom labels 9 pt, panel labels 10 pt at 160 mm; no structural edits')
    path=B/'figures/final_5_structures_160mm.png';canvas.save(path,dpi=(DPI,DPI));register(path,width_mm,height_mm,'Native 600 DPI molecular drawings; no upsampling')
    path=B/'figures/final_5_structures_160mm.pdf';renderPDF.drawToFile(svg2rlg(io.BytesIO(text.encode('utf-8'))),str(path));register(path,width_mm,height_mm,'Vector structure grid converted from SVG')

def export(fig,stem,width,height,description):
    for ext in ['png','pdf','svg']:
        path=B/'figures'/f'{stem}.{ext}';fig.savefig(path,dpi=DPI,facecolor='white')
        if ext=='png':
            with Image.open(path) as im:rgb=im.convert('RGB')
            rgb.save(path,dpi=(DPI,DPI))
        register(path,width,height,description)

def pocket_figures(frame,contacts,viewdata):
    rec=receptor_atoms();xyz=rec[['x','y','z']].to_numpy()
    with rdBase.BlockLogs():protein=Chem.MolFromPDBBlock(RECEPTOR.read_text(),sanitize=False,removeHs=False)
    lookup={int(r.serial):i for i,r in enumerate(rec.itertuples())};bonds=[]
    for b in protein.GetBonds():
        a=protein.GetAtomWithIdx(b.GetBeginAtomIdx()).GetPDBResidueInfo().GetSerialNumber()
        d=protein.GetAtomWithIdx(b.GetEndAtomIdx()).GetPDBResidueInfo().GetSerialNumber()
        if a in lookup and d in lookup:bonds.append((lookup[a],lookup[d]))
    # One camera and one distance scale across the five candidates.
    first=Chem.MolFromMolBlock(viewdata[0]['sdf'],sanitize=False,removeHs=False)
    coords0=first.GetConformer().GetPositions();heavy0=[a.GetIdx() for a in first.GetAtoms() if a.GetAtomicNum()>1]
    _,_,basis=np.linalg.svd(coords0[heavy0]-coords0[heavy0].mean(0),full_matrices=False)
    sight=basis[-1]+.2*basis[0];sight/=np.linalg.norm(sight)
    elev=float(np.degrees(np.arcsin(sight[2])));azim=float(np.degrees(np.arctan2(sight[1],sight[0])))
    center=np.array([9.3595,-36.2905,26.556])
    pocket_indices=rec.index[rec.residue_id.isin(contacts.residue_id)]
    half=float(np.abs(xyz[pocket_indices]-center).max()*1.04)
    width,height=160,170
    pdfpath=B/'figures/final_5_pocket_contacts_160mm.pdf'
    with PdfPages(pdfpath) as pages:
        for r in frame.itertuples():
            data=next(x for x in viewdata if x['label']==r.candidate_label)
            c=contacts[contacts.candidate_label==r.candidate_label].sort_values('min_distance_A')
            with rdBase.BlockLogs():mol=Chem.MolFromMolBlock(data['sdf'],sanitize=False,removeHs=False)
            coords=mol.GetConformer().GetPositions();heavy=[a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum()>1]
            keep=set(rec.index[rec.residue_id.isin(c.residue_id)])
            fig=plt.figure(figsize=(width/25.4,height/25.4))
            gs=fig.add_gridspec(2,2,width_ratios=[1.10,1],left=.005,right=.965,top=.845,bottom=.13,wspace=.33,hspace=.10)
            for row,angle in enumerate([azim,azim+90]):
                ax=fig.add_subplot(gs[row,0],projection='3d');ax.set_proj_type('ortho')
                for a,b in bonds:
                    if a in keep and b in keep:ax.plot(*xyz[[a,b]].T,color='#a7adb3',lw=.55,alpha=.55)
                for bond in mol.GetBonds():
                    a,b=bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
                    if a not in heavy or b not in heavy:continue
                    midpoint=(coords[a]+coords[b])/2
                    for idx in [a,b]:ax.plot(*np.array([coords[idx],midpoint]).T,color=COLORS.get(mol.GetAtomWithIdx(idx).GetSymbol(),'#333'),lw=1.5)
                ax.scatter(*coords[heavy].T,s=5,c=[COLORS.get(mol.GetAtomWithIdx(i).GetSymbol(),'#333') for i in heavy],depthshade=False)
                for co in data['contacts']:ax.plot(*np.array([co['ligand_xyz'],co['receptor_xyz']]).T,color='#b45f00',lw=.55,ls='--',alpha=.8)
                ax.set(xlim=(center[0]-half,center[0]+half),ylim=(center[1]-half,center[1]+half),zlim=(center[2]-half,center[2]+half))
                ax.set_box_aspect([1,1,1],zoom=1.65);ax.view_init(elev=elev,azim=angle);ax.set_axis_off()
                ax.set_title(f'View {row+1}: azimuth {angle:.0f}°',fontsize=9,pad=-5)
            ax=fig.add_subplot(gs[:,1]);y=np.arange(len(c));norm=Normalize(2,5)
            ax.barh(y,c.min_distance_A,color=plt.get_cmap('viridis_r')(norm(c.min_distance_A)),height=.68)
            ax.set_yticks(y,[x.replace('A:','') for x in c.residue_id],fontsize=9)
            ax.invert_yaxis();ax.set_xlim(0,5.65);ax.set_xticks([0,2,4,5]);ax.tick_params(axis='x',labelsize=9)
            ax.set_xlabel('Closest distance (Å)',fontsize=9)
            ax.set_title(f'All {len(c)} residues ≤ 5 Å',fontsize=9,pad=8)
            for yi,v in zip(y,c.min_distance_A):ax.text(v+.055,yi,f'{v:.2f}',va='center',fontsize=8.5)
            ax.axvline(5,color='#333',ls=':',lw=.8)
            fig.text(.03,.973,f'{r.candidate_label}  {r.chembl_id}  |  {r.membership_group}',fontsize=11,weight='bold',va='top')
            fig.text(.03,.935,f'Affinity {r.affinity:.3f} kcal/mol  |  CNNscore {r.CNNscore:.3f}',fontsize=10)
            fig.text(.03,.902,f'CNNaffinity {r.CNNaffinity:.3f}  |  LE {r.ligand_efficiency_docking:.3f}',fontsize=10)
            fig.text(.03,.060,'Orange dashes: closest heavy-atom pair per residue.',fontsize=9)
            fig.text(.03,.037,'Geometric proximity only; no hydrogen-bond assignment.',fontsize=9)
            fig.text(.03,.014,'8S9A chain A; common orthographic views, 90° apart.',fontsize=8.5)
            export(fig,f'{r.candidate_label}_{r.chembl_id}_pocket_160mm',width,height,'Two orthographic views of unchanged selected pose and all <=5 Å residues; common camera and distance scale; 8.5–11 pt')
            pages.savefig(fig);plt.close(fig)
    register(pdfpath,width,height,'Five pages, one selected pose per page; original coordinates; geometric contacts')
    order=contacts[['residue_id','residue_number']].drop_duplicates().sort_values('residue_number').residue_id.tolist()
    pivot=contacts.pivot(index='residue_id',columns='candidate_label',values='min_distance_A').reindex(index=order,columns=frame.candidate_label)
    pivot.to_csv(B/'pocket_contact_heatmap_data.csv',encoding='utf-8-sig')
    width,height=160,165
    fig,ax=plt.subplots(figsize=(width/25.4,height/25.4));fig.subplots_adjust(left=.23,right=.87,top=.87,bottom=.10)
    cmap=plt.get_cmap('viridis_r').copy();cmap.set_bad('#ededed')
    im=ax.imshow(np.ma.masked_invalid(pivot.to_numpy()),aspect='auto',cmap=cmap,vmin=2,vmax=5)
    ax.set_yticks(range(len(order)),[x.replace('A:','') for x in order],fontsize=9)
    ax.set_xticks(range(5),frame.candidate_label,fontsize=10)
    for i in range(len(order)):
        for j in range(5):
            v=pivot.iloc[i,j]
            if not pd.isna(v):ax.text(j,i,f'{v:.2f}',ha='center',va='center',fontsize=8,color='white' if v>3.6 else '#101010')
    fig.colorbar(im,ax=ax,fraction=.045,pad=.035,label='Minimum distance (Å)')
    fig.text(.03,.965,'Final five: 5 Å residue-contact comparison',fontsize=11,weight='bold')
    fig.text(.03,.925,'Gray: no contact within 5 Å. Chain A throughout.',fontsize=9)
    fig.text(.03,.025,'Distances describe geometric proximity, not typed interactions.',fontsize=9)
    export(fig,'final_5_residue_contacts_160mm',width,height,'All contact residues of the final five; gray missing cells mean no atom pair <=5 Å; common 2–5 Å color scale')
    plt.close(fig)
    return dict(common_elevation_degrees=elev,common_azimuth_degrees=azim,second_azimuth_degrees=azim+90,
        center_xyz_A=center.tolist(),half_range_A=half,original_coordinates_changed=False)

def main():
    frame=pd.read_parquet(B/'final_candidates_5.parquet');contacts=pd.read_parquet(B/'residue_contacts_5A.parquet')
    view=json.loads((B/'viewer_data_5.json').read_text())
    with plt.rc_context({'font.family':'DejaVu Sans','font.size':9,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'}):
        structures(frame);print('Structure SVG, vector PDF and native 600 DPI PNG done.',flush=True)
        viewmeta=pocket_figures(frame,contacts,view);print('Pocket panels and common-scale residue heatmap done.',flush=True)
    report=dict(status='generated_and_metadata_verified',target='A4 coursework report, body 11 pt; assumed full text width 160 mm',
        no_publisher_compliance_claim=True,figure_width_mm=160,png_dpi=600,fonts='Panel titles 11 pt, body 9–10 pt; contact numbers 8.5 pt, atom labels 9 pt',
        source_data=['final_candidates_5.parquet','residue_contacts_5A.parquet','viewer_data_5.json','../receptor/8S9A_A_receptor.pdb'],
        molecular_geometry_unchanged=True,protein_view=viewmeta,files=manifest,
        versions={p:importlib.metadata.version(p) for p in ['matplotlib','reportlab','svglib','pypdf','pillow','rdkit']})
    (B/'figure_export_manifest.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    (B/'figure_requirements.txt').write_text('\n'.join(f'{p}=={importlib.metadata.version(p)}' for p in ['reportlab','svglib','pypdf'])+'\n',encoding='utf-8')
    print('Figure metadata:',len(manifest),'files; exact physical PDF dimensions checked.')

if __name__=='__main__':main()
