from pathlib import Path
import re,html
p=Path(__file__).resolve().parent/'raw/bindingdb_P29597_index.html'
t=p.read_text(encoding='utf-8')
print('BYTES',len(t))
for line in t.splitlines():
    if 'BDBpoly_' in line or 'BDBcomp_' in line:
        print(html.unescape(line))
