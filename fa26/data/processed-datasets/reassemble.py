from pathlib import Path
import hashlib,json
base=Path(__file__).resolve().parent
m=json.loads((base/'dataset_archive_manifest.json').read_text())
output=base/m['original_name']
if output.exists():raise SystemExit('Output ZIP already exists; rename it before reassembling.')
for part in m['parts']:
 p=base/part['name']
 if not p.is_file() or p.stat().st_size!=part['size']:raise SystemExit('Missing or incomplete part: '+part['name'])
whole=hashlib.sha256()
with output.open('xb') as target:
 for part in m['parts']:
  h=hashlib.sha256()
  with (base/part['name']).open('rb') as source:
   while chunk:=source.read(8*1024**2):
    h.update(chunk);whole.update(chunk);target.write(chunk)
  if h.hexdigest()!=part['sha256']:raise SystemExit('Checksum mismatch: '+part['name']+'; output is incomplete.')
if whole.hexdigest()!=m['original_sha256']:raise SystemExit('Reconstructed ZIP checksum mismatch.')
print('Verified ZIP ready: '+str(output))
