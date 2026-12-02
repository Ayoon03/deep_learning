from pathlib import Path
from urllib.parse import urlparse,parse_qs,urljoin
import re,html,json,hashlib,datetime,time,csv,io,collections
import requests
ROOT=Path(__file__).resolve().parent
RAW=ROOT/'raw/bindingdb'; RAW.mkdir(exist_ok=True)
LOG=ROOT/'bindingdb_download_manifest.json'
log=json.loads(LOG.read_text()) if LOG.exists() else []

def download(url,name):
    dest=RAW/name
    if dest.exists(): return dest
    verified=True
    for attempt in range(3):
        try:
            try: r=requests.get(url,timeout=(15,90),verify=verified)
            except requests.exceptions.SSLError:
                verified=False
                r=requests.get(url,timeout=(15,90),verify=False)
            r.raise_for_status(); dest.write_bytes(r.content)
            log.append(dict(url=url,final_url=r.url,file=str(dest.relative_to(ROOT)),retrieved_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),sha256=hashlib.sha256(r.content).hexdigest(),bytes=len(r.content),tls_certificate_verified=verified))
            LOG.write_text(json.dumps(log,indent=2),encoding='utf-8')
            print(name,len(r.content),flush=True); time.sleep(1)
            return dest
        except requests.RequestException:
            if attempt==2: raise
            time.sleep(2)

def main():
    t=(ROOT/'raw/bindingdb_P_index.html').read_text(encoding='utf-8')
    links=[]
    for line in t.splitlines():
        if '/P29597/entry' not in line: continue
        for url in re.findall(r'href="([^"]+)"[^>]*>TSV',line):
            path=parse_qs(urlparse(html.unescape(url)).query)['download_file'][0]
            # Some complex download links contain a duplicate /rwd; normalize it.
            path=path.replace('/rwd/rwd/','/rwd/')
            links.append(urljoin('https://www.bindingdb.org',path))
    links=sorted(set(links)); assert links
    (ROOT/'bindingdb_target_links.json').write_text(json.dumps(dict(accession='P29597',index_url='https://www.bindingdb.org/rwd/bind/ByUniProtids.jsp?anchor=P',links=links),indent=2),encoding='utf-8')
    for url in links: download(url,Path(urlparse(url).path).name)
    # Combine source TSVs; retain source file column and union headers for complexes.
    rows=[]; headers=[]
    for url in links:
        name=Path(urlparse(url).path).name
        data=(RAW/name).read_text(encoding='utf-8-sig')
        assert data.lstrip()[:1]!='<',f'HTML instead of TSV: {name}'
        lines=csv.reader(io.StringIO(data),delimiter='\t')
        original_headers=next(lines)
        counts=collections.Counter()
        unique_headers=[]
        for col in original_headers:
            counts[col]+=1
            unique_headers.append(col if counts[col]==1 else f'{col} [chain {counts[col]}]')
        reader=csv.DictReader(io.StringIO(data),delimiter='\t',fieldnames=unique_headers)
        next(reader)  # original header; repeated chain columns are preserved above
        assert 'Ligand SMILES' in reader.fieldnames,reader.fieldnames
        for col in reader.fieldnames:
            if col not in headers: headers.append(col)
        for row in reader:
            row.pop(None,None); row['source_tsv']=name; rows.append(row)
    headers+=['source_tsv']
    out=ROOT/'bindingdb_P29597.tsv'
    with out.open('w',encoding='utf-8',newline='') as f:
        w=csv.DictWriter(f,fieldnames=headers,delimiter='\t');w.writeheader();w.writerows(rows)
    (ROOT/'bindingdb_combined_manifest.json').write_text(json.dumps(dict(file=out.name,rows=len(rows),source_files=len(links),sha256=hashlib.sha256(out.read_bytes()).hexdigest(),created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),method='Concatenated all TSV links associated with P29597 on the UniProt browse index; source_tsv retained; no measurement rows dropped'),indent=2),encoding='utf-8')
    print('COMBINED_ROWS',len(rows)); print('N_COLUMNS',len(headers))

if __name__=='__main__': main()
