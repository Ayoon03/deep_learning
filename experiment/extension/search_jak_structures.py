from __future__ import annotations
import json,hashlib,datetime,requests
from pathlib import Path
import pandas as pd
ROOT=Path(__file__).resolve().parents[2]; OUT=Path(__file__).resolve().parent
API='https://search.rcsb.org/rcsbsearch/v2/query'; DATA='https://data.rcsb.org/rest/v1/core'

def search(term):
    payload={'query':{'type':'terminal','service':'full_text','parameters':{'value':term}},
        'return_type':'entry','request_options':{'paginate':{'start':0,'rows':100},'scoring_strategy':'combined'}}
    r=requests.post(API,json=payload,timeout=90)
    obj={'term':term,'url':API,'http_status':r.status_code,'response_text':r.text}
    if r.status_code==200: obj['ids']=[x['identifier'] for x in r.json().get('result_set',[])]
    return obj

def main():
    OUT.mkdir(parents=True,exist_ok=True); (OUT/'structures').mkdir(exist_ok=True)
    queries={}
    for iso in ['JAK1','JAK2','JAK3']:
        queries[iso+'_JH2']=search(iso+' JH2')
        queries[iso+'_peficitinib']=search(iso+' peficitinib')
    chosen={'JAK1':'6AAH','JAK2':'6AAJ','JAK3':'6AAK'}
    records=[]
    for iso,pdb in chosen.items():
        e=requests.get(f'{DATA}/entry/{pdb}',timeout=45); e.raise_for_status(); entry=e.json()
        entity=requests.get(f'{DATA}/polymer_entity/{pdb}/1',timeout=45); entity.raise_for_status(); ent=entity.json()
        seqinfo=ent.get('entity_poly',{})
        ids=ent.get('rcsb_polymer_entity_container_identifiers',{})
        file_url=f'https://files.rcsb.org/download/{pdb}.cif'
        cr=requests.get(file_url,timeout=90); cr.raise_for_status()
        outpath=OUT/'structures'/f'{pdb}.cif'; outpath.write_bytes(cr.content)
        title=entry.get('struct',{}).get('title')
        resolution=entry.get('rcsb_entry_info',{}).get('resolution_combined')
        rec={'isoform':iso,'pdb_id':pdb,'RCSB_title':title,'resolution_A':resolution,
            'sequence_length':seqinfo.get('rcsb_sample_sequence_length'),
            'uniprot_accessions':ids.get('uniprot_ids'),
            'pdb_entity_description':ent.get('rcsb_polymer_entity',{}).get('pdbx_description'),
            'selected_search_term':iso+'_peficitinib','selected_term_found_id':pdb in queries[iso+'_peficitinib'].get('ids',[]),
            'coordinate_url':file_url,'coordinate_sha256':hashlib.sha256(cr.content).hexdigest(),
            'coordinate_path':outpath.relative_to(OUT).as_posix(),
            'domain_classification':'JH1 kinase domain; peficitinib-bound'}
        records.append(rec)
    # Include a short, direct identity check for misleading JAK1 JH2 full-text hits.
    misleading=[]
    for pdb in ['7K7O','7K7Q','6NSL','5C01','5C03']:
        r=requests.get(f'{DATA}/entry/{pdb}',timeout=45)
        if r.ok:
            j=r.json(); misleading.append({'pdb_id':pdb,'title':j.get('struct',{}).get('title'),
                'polymer_entity_1_uniprot_ids':requests.get(f'{DATA}/polymer_entity/{pdb}/1',timeout=45).json().get('rcsb_polymer_entity_container_identifiers',{}).get('uniprot_ids')})
    payload={'queried_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
        'search_api':API,'data_api':DATA,'queries':queries,'selected_structures':records,'misleading_JAK1_JH2_full_text_hits_checked':misleading,
        'interpretation':'The three selected entries are matched human JAK1/2/3 peficitinib-bound JH1 kinase-domain structures, not JH2. RCSB full-text JH2 queries did not yield an experimentally solved JAK1/JAK3 JH2 pair; JAK1 query hits include entries whose metadata identify TYK2. Docking these JH1 structures cannot establish selectivity for the 8S9A TYK2 JH2 allosteric site.'}
    (OUT/'jak_structure_search.json').write_text(json.dumps(payload,indent=2,ensure_ascii=False),encoding='utf-8')
    pd.DataFrame(records).to_csv(OUT/'jak_structure_candidates.csv',index=False)
    print(json.dumps({k:{'status':v['http_status'],'ids':v.get('ids',[])[:15]} for k,v in queries.items()},indent=2))
    print(json.dumps(records,indent=2))
if __name__=='__main__': main()
