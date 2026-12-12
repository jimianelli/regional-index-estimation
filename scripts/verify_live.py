#!/usr/bin/env python3
"""Check the deployed publication against every file in its release manifest."""
from pathlib import Path
from urllib.parse import quote
from concurrent.futures import ThreadPoolExecutor,as_completed
import argparse,csv,hashlib,json,subprocess
ROOT=Path(__file__).resolve().parents[1]
p=argparse.ArgumentParser();p.add_argument('--base',required=True);a=p.parse_args()
rows=[r for r in csv.DictReader((ROOT/'publication/release_manifest.csv').open())
      if r['file']!='docs/.nojekyll']
def check(row):
    path=row['file'].removeprefix('docs/')
    url=a.base.rstrip('/')+'/'+quote(path,safe='/')+'?release='+row['sha256'][:12]
    try:
        run=subprocess.run(['curl','--silent','--show-error','--location','--max-time','45',
            '--retry','2','--header','Cache-Control: no-cache','--write-out','\\n%{http_code}',url],
            stdout=subprocess.PIPE,stderr=subprocess.PIPE)
        if run.returncode:raise RuntimeError(run.stderr.decode(errors='replace').strip())
        content,code=run.stdout.rsplit(b'\n',1);status=int(code)
        digest=hashlib.sha256(content).hexdigest()
        return dict(file=row['file'],http_status=status,bytes=len(content),sha256_match=digest==row['sha256'])
    except Exception as e:
        return dict(file=row['file'],http_status=0,bytes=0,sha256_match=False,error=str(e))
results=[]
with ThreadPoolExecutor(max_workers=6) as pool:
    futures=[pool.submit(check,row) for row in rows]
    for f in as_completed(futures):results.append(f.result())
results.sort(key=lambda r:r['file'])
passed=all(r['http_status']==200 and r['sha256_match'] for r in results)
report=dict(passed=passed,base_url=a.base,verified_date='2026-12-11',files_checked=len(results),deployment_control_files_excluded=['docs/.nojekyll'],
    html_pages_checked=sum(r['file'].endswith('.html') for r in results),
    bytes_checked=sum(r['bytes'] for r in results),results=results)
(ROOT/'publication/live_validation.json').write_text(json.dumps(report,indent=2)+'\n')
print(json.dumps({k:v for k,v in report.items() if k!='results'},indent=2))
if not passed:
    print(json.dumps([r for r in results if not r['sha256_match']],indent=2))
    raise SystemExit(1)
