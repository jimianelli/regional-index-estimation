#!/usr/bin/env python3
"""Build a path-preserving reading package from the frozen local study.

Run: python3 scripts/build_site.py --source /path/to/study
Publication changes navigation and Markdown link destinations only. Model runs
and their saved outputs remain in the authoritative study directory.
"""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urlsplit, unquote
import argparse, csv, hashlib, html, json, os, re, shutil, subprocess, tempfile
ROOT=Path(__file__).resolve().parents[1]
DOCS=ROOT/'docs'
class Links(HTMLParser):
    def __init__(self,text):
        super().__init__();self.refs=[];self.feed(text)
    def handle_starttag(self,tag,attrs):
        a=dict(attrs)
        if tag=='a' and 'href' in a:self.refs.append(a['href'])
        if tag in ('img','script','iframe') and 'src' in a:self.refs.append(a['src'])
        if tag=='link' and 'href' in a:self.refs.append(a['href'])
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def render(path,log):
    env=os.environ.copy()
    env.update(R_PROFILE_USER='/dev/null',R_ENVIRON_USER='/dev/null',R_HISTFILE='/dev/null')
    run=subprocess.run(['quarto','render',path.name,'--to','html','--execute','--no-cache'],
        cwd=path.parent,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT)
    log.write_text(run.stdout)
    if run.returncode or re.search(r'(^|\n)(ERROR|WARNING)',run.stdout):
        raise RuntimeError(f'Render failed or warned: {path.name}; see {log.name}')
def md_links(text):return re.findall(r'\[[^\]]*\]\(([^\s)]+)(?:\s+[^)]*)?\)',text)
def resolve(base,url):
    u=urlsplit(html.unescape(url))
    if u.scheme or u.netloc or not u.path:return None
    p=(base.parent/unquote(u.path)).resolve()
    return p

def main(source):
    source=source.resolve();DOCS.mkdir(exist_ok=True)
    (ROOT/'.build').mkdir(exist_ok=True)
    before={str(p.relative_to(source)):sha(p) for p in source.rglob('*') if p.is_file()}
    # A clean-session render in an isolated copy preserves the source archive.
    with tempfile.TemporaryDirectory(prefix='rsi-pages-') as tmp:
        work=(Path(tmp)/'study').resolve();shutil.copytree(source,work)
        render(work/'management_report/report.qmd',ROOT/'.build/management-render.log')
        run=subprocess.run(['python3','R/validate_report.py'],cwd=work/'management_report',text=True,capture_output=True)
        (ROOT/'.build/management-validation.log').write_text(run.stdout+run.stderr)
        if run.returncode:raise RuntimeError('Management report validation failed')
        seeds=sorted(work.rglob('*.html'))
        # Freeze scientific text, embedded scripts and images before navigation edits.
        class Content(HTMLParser):
            def __init__(self,text):
                super().__init__(convert_charrefs=True);self.text=[];self.images=[];self.feed(text)
            def handle_data(self,data):self.text.append(data)
            def handle_starttag(self,tag,attrs):
                if tag=='img':self.images.append(dict(attrs).get('src',''))
        digest=lambda value:hashlib.sha256(value.encode()).hexdigest()
        scientific=[]
        for f in seeds:
            raw=f.read_text();parsed=Content(raw)
            clean=re.sub(r'<(?:script|style)\b[^>]*>.*?</(?:script|style)>','',raw,flags=re.S|re.I)
            visible=' '.join(''.join(Content(clean).text).split())
            scientific.append(dict(file=str(f.relative_to(work)),source_file_sha256=sha(f),
                visible_text_sha256=digest(visible),
                embedded_script_sha256=[digest(v) for v in re.findall(r'<script\b[^>]*>.*?</script>',raw,re.S|re.I)],
                image_source_sha256=[digest(v) for v in parsed.images]))
        (ROOT/'publication/scientific_content_manifest.json').write_text(json.dumps(scientific,indent=2)+'\n')
        queue=list(seeds);selected=set();directories=set()
        while queue:
            f=queue.pop()
            if f in selected:continue
            if not f.is_relative_to(work):raise RuntimeError('Link outside study')
            if f.is_dir():directories.add(f.relative_to(work));continue
            if not f.exists():raise FileNotFoundError(f.relative_to(work))
            selected.add(f)
            refs=Links(f.read_text()).refs if f.suffix=='.html' else md_links(f.read_text()) if f.suffix=='.md' else []
            for url in refs:
                p=resolve(f,url)
                if p is not None:queue.append(p)
        expected_dirs={Path('management_report/sources')}
        if directories != expected_dirs:raise RuntimeError(f'Unexpected linked directories: {directories}')
        for f in selected:
            target=DOCS/f.relative_to(work);target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,target)
        # Keep editable manuscript sources and bibliographies alongside the HTML.
        for pattern in ('*.qmd','*.bib'):
            for f in work.rglob(pattern):
                target=DOCS/f.relative_to(work);target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(f,target)
        (ROOT/'publication/input_manifest.csv').parent.mkdir(exist_ok=True)
        with (ROOT/'publication/input_manifest.csv').open('w') as out:
            w=csv.writer(out,lineterminator="\n");w.writerow(['file','source_sha256'])
            for f in sorted(selected):w.writerow([str(f.relative_to(work)),sha(f)])
    # Convert linked Markdown to readable HTML; preserve original downloads.
    guides=sorted(DOCS.rglob('*.md'))
    header='---\nlang: en\nformat:\n  html:\n    theme: cosmo\n    embed-resources: true\n    toc: true\nlightbox: true\n---\n\n'
    for i,f in enumerate(guides):
        q=f.with_suffix('.qmd');q.write_text(header+f.read_text())
        render(q,ROOT/f'.build/guide-{i:02d}.log')
    for name,dest in [('index.qmd','index.qmd'),('technical-reports.qmd','technical-reports.qmd'),
                      ('sources.qmd','management_report/sources/index.qmd')]:
        p=DOCS/dest;p.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(ROOT/'site-source'/name,p);render(p,ROOT/f'.build/{name}.log')
    for f in DOCS.rglob('*.html'):
        s=f.read_text()
        def rewrite(m):
            href=html.unescape(m.group(1));u=urlsplit(href)
            if not u.scheme and not u.netloc and u.path.endswith('.md'):
                href=u._replace(path=u.path[:-3]+'.html').geturl()
                return 'href="'+html.escape(href,quote=True)+'"'
            return m.group(0)
        # Embedded script and style contents must remain byte-for-byte intact.
        segments=re.split(r'(<script\b[^>]*>.*?</script\s*>|<style\b[^>]*>.*?</style\s*>)',s,flags=re.I|re.S)
        for i in range(0,len(segments),2):
            segments[i]=re.sub(r'href="([^"]*)"',rewrite,segments[i])
        s=''.join(segments)
        rel=lambda p:os.path.relpath(DOCS/p,f.parent).replace(os.sep,'/')
        nav='<nav aria-label="Report collection" style="padding:0.75rem 1rem;background:#eef2f4;display:flex;flex-wrap:wrap;gap:1rem;font-family:system-ui">'
        for label,target in [('Home','index.html'),('Management report','management_report/report.html'),('Technical reports','technical-reports.html')]:
            nav+=f'<a href="{rel(target)}">{label}</a>'
        nav+='</nav>'
        s=re.sub(r'(<body\b[^>]*>)',r'\1\n'+nav,s,count=1)
        f.write_text(s)
    (DOCS/'.nojekyll').write_text('')
    after={str(p.relative_to(source)):sha(p) for p in source.rglob('*') if p.is_file()}
    if before!=after:raise RuntimeError('Source study changed during publication build')
    result=dict(source_files_preserved=len(before),source_files_changed=0,
        original_html_reports=len(seeds),markdown_guides=len(guides),selected_files=len(selected),
        clean_management_render=True,render_exit_code=0,model_fits_rerun=0,
        publication_date='2026-12-11',scientific_content_date='2026-09-21')
    (ROOT/'publication/build.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',required=True,type=Path)
    main(p.parse_args().source)
