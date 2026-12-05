from pathlib import Path
import hashlib,csv
r=Path(__file__).resolve().parent
with (r/'manifest.csv').open(newline='') as f: rows=list(csv.DictReader(f))
for x in rows:
 p=r/x['file']; assert p.is_file(),x['file']; assert hashlib.sha256(p.read_bytes()).hexdigest()==x['sha256'],x['file']
print(f'Verified {len(rows)} input files.')
