#!/usr/bin/env python3
"""Validate the staged GitHub Pages reading package and scoped release content."""
from pathlib import Path
from html.parser import HTMLParser
from urllib.parse import urlsplit, unquote
import base64
import csv
import hashlib
import json
import re
import zipfile

ROOT = Path(__file__).resolve().parents[1]
DOCS = ROOT / 'docs'
PUBLICATION = ROOT / 'publication'
IGNORED_PARTS = {'.git', '.build', '__pycache__'}
TEXT_SUFFIXES = {'.html', '.md', '.qmd', '.bib', '.R', '.r', '.py', '.json',
                 '.csv', '.txt', '.yml', '.yaml', '.css', '.js', '.toml'}
ALLOWED_RDS = {
    'scenarios/west_to_east_50pct_2000_2010/appendix_covariance/output/correlated_rema_fit.rds',
    'scenarios/replicated_30/output/robustness_bootstrap.rds',
}

class Page(HTMLParser):
    def __init__(self, path):
        super().__init__(convert_charrefs=True)
        self.path = path
        self.links = []
        self.ids = []
        self.images = []
        self.tables = 0
        self.lang = None
        self.has_report_navigation = False
        self.text = []
        self.feed(path.read_text())

    def handle_starttag(self, tag, attrs):
        a = dict(attrs)
        if 'id' in a:
            self.ids.append(a['id'])
        if tag == 'nav' and a.get('aria-label') == 'Report collection':
            self.has_report_navigation = True
        if tag == 'html':
            self.lang = a.get('lang')
        if tag == 'img':
            self.images.append(a)
        if tag == 'table':
            self.tables += 1
        if tag in {'a', 'link'} and 'href' in a:
            self.links.append((tag, a['href'], a))
        if tag in {'img', 'script', 'iframe', 'source', 'video', 'audio'} and 'src' in a:
            self.links.append((tag, a['src'], a))

    def handle_data(self, data):
        self.text.append(data)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def main():
    assert (PUBLICATION / 'build.json').exists(), 'Build completion record required'
    build = json.loads((PUBLICATION / 'build.json').read_text())
    errors = []
    def check(condition, message):
        if not condition:
            errors.append(message)

    paths = sorted(DOCS.rglob('*.html'))
    pages = {p.resolve(): Page(p) for p in paths}
    checked_links = 0
    checked_anchors = 0
    checked_images = 0
    checked_navigation = 0
    for p, page in pages.items():
        rel = str(p.relative_to(DOCS))
        check(bool(page.lang), f'{rel}: missing document language')
        check(len(page.ids) == len(set(page.ids)), f'{rel}: duplicate IDs')
        check('quarto-unresolved-ref' not in p.read_text(), f'{rel}: unresolved cross-reference')
        for img in page.images:
            checked_images += 1
            check(bool(img.get('alt', '').strip()), f'{rel}: image lacks alternative text')
        check(page.has_report_navigation, f'{rel}: shared report navigation missing')
        checked_navigation += 1
        for tag, href, attrs in page.links:
            u = urlsplit(href)
            check(u.scheme != 'file', f'{rel}: local file URL')
            if u.scheme or u.netloc or not href:
                continue
            # Root-relative links would bypass a project site's repository prefix.
            check(not u.path.startswith('/'), f'{rel}: root-relative public link {u.path}')
            target = (p.parent / unquote(u.path)).resolve() if u.path else p
            check(target.is_relative_to(DOCS), f'{rel}: link leaves public site')
            if target.is_dir():
                target = target / 'index.html'
            check(target.exists(), f'{rel}: missing target {u.path}')
            checked_links += 1
            if u.fragment and target.suffix == '.html' and target in pages:
                check(unquote(u.fragment) in pages[target].ids,
                      f'{rel}: missing anchor {u.path}#{u.fragment}')
                checked_anchors += 1

    mpath = (DOCS / 'management_report/report.html').resolve()
    management = pages[mpath]
    mhtml = mpath.read_text()
    mtext = ' '.join(management.text)
    check(len(management.images) == 7, 'Management report: seven images expected')
    check(management.tables == 10, 'Management report: ten tables expected')
    check(sum(i.startswith('ref-') for i in management.ids) == 12,
          'Management report: twelve cited sources expected')
    lightboxes = [a for tag, href, a in management.links if
                  'lightbox' in a.get('class', '').split()]
    check(len(lightboxes) == 7 and 'GLightbox' in mhtml,
          'Management report: seven expandable figures expected')
    check('REMA and its extensions omit changes in regional age structure.' in mtext,
          'Management report: requested age-structure limitation missing')
    for headline in ['4.96', '6.24', '6.36', '6.80', '7.87', '9.59', '2.20', '3.38',
                     '18 of 30', '1 of 30', 'relative population number']:
        check(headline in mtext, f'Management report: missing verified headline {headline}')
    for anchor in ['sec-longnose', 'sec-sablefish', 'sec-supporting-reports']:
        check(anchor in management.ids, f'Management report: missing anchor {anchor}')
    expected_images = {digest(p.read_bytes()) for p in
                       (DOCS / 'management_report/figures').glob('*.png')}
    embedded_images = set()
    for img in management.images:
        src = img.get('src', '')
        check(src.startswith('data:image/png;base64,'),
              'Management report: expected self-contained PNG')
        if src.startswith('data:image/png;base64,'):
            embedded_images.add(digest(base64.b64decode(src.split(',', 1)[1])))
    check(embedded_images == expected_images and len(embedded_images) == 7,
          'Management report: embedded/source PNG mismatch')

    input_manifest = list(csv.DictReader((PUBLICATION / 'input_manifest.csv').open()))
    unchanged_downloads = 0
    for entry in input_manifest:
        p = DOCS / entry['file']
        if p.suffix != '.html':
            check(digest(p.read_bytes()) == entry['source_sha256'],
                  f"Source download changed: {entry['file']}")
            unchanged_downloads += 1
    content_manifest = json.loads((PUBLICATION / 'scientific_content_manifest.json').read_text())
    for entry in content_manifest:
        p = DOCS / entry['file']
        text = p.read_text()
        scripts = [digest(s.encode()) for s in re.findall(
            r'<script\b[^>]*>.*?</script>', text, re.S | re.I)]
        check(scripts == entry['embedded_script_sha256'],
              f"Embedded JavaScript changed: {entry['file']}")
        image_sources = [digest(i.get('src', '').encode()) for i in pages[p.resolve()].images]
        check(image_sources == entry['image_source_sha256'],
              f"Original report image sources changed: {entry['file']}")
        clean = re.sub(r'\n<nav aria-label="Report collection"[^>]*>.*?</nav>', '', text, count=1)
        clean = re.sub(r'<(?:script|style)\b[^>]*>.*?</(?:script|style)>', '', clean, flags=re.S | re.I)
        reader = Page.__new__(Page)
        HTMLParser.__init__(reader, convert_charrefs=True)
        reader.path = p; reader.links = []; reader.ids = []; reader.images = []
        reader.tables = 0; reader.lang = None; reader.text = []; reader.has_report_navigation = False
        reader.feed(clean)
        visible = ' '.join(''.join(reader.text).split())
        check(digest(visible.encode()) == entry['visible_text_sha256'],
              f"Scientific report text changed: {entry['file']}")

    # Patterns are assembled so the scanner can also examine its own source.
    local_path_pattern = '/' + '(?:' + '|'.join(['Users', 'private/var', 'var/folders']) + ')/'
    patterns = {
        'absolute_local_path': re.compile(local_path_pattern),
        'credential_assignment': re.compile(
            r'(?i)(?:api[_-]?key|access[_-]?token|secret[_-]?key|password)\s*[=:]\s*'
            r'["\x27][^"\x27\s]{8,}["\x27]'),
        'known_token_shape': re.compile(
            r'gh[pousr]' + r'_[A-Za-z0-9]{20,}|' +
            'AK' + r'IA[0-9A-Z]{16}|' + 's' + r'k-[A-Za-z0-9]{20,}|' +
            '-----BE' + r'GIN (?:RSA |EC |OPENSSH )?PRIVATE KEY-----'),
        'embedded_database_credentials': re.compile(
            r'(?:postgres(?:ql)?|mysql|mssql|mongodb)' +
            r'://[^\s/:]+:[^\s/@]+@', re.IGNORECASE),
    }
    scanned_files = 0
    zip_members = 0
    sensitive_hits = []
    def scan_text(label, text):
        for kind, pattern in patterns.items():
            count = len(pattern.findall(text))
            if count:
                sensitive_hits.append({'file': label, 'kind': kind, 'count': count})

    files = [p for p in ROOT.rglob('*') if p.is_file() and
             not any(part in IGNORED_PARTS for part in p.relative_to(ROOT).parts)]
    for p in files:
        rel = str(p.relative_to(ROOT))
        if p.suffix in TEXT_SUFFIXES or p.name in {'.gitignore', '.nojekyll'}:
            scan_text(rel, p.read_text(errors='replace'))
            scanned_files += 1
        if p.suffix.lower() == '.zip':
            with zipfile.ZipFile(p) as archive:
                for name in archive.namelist():
                    if Path(name).suffix in TEXT_SUFFIXES or Path(name).suffix == '.log':
                        scan_text(rel + '::' + name, archive.read(name).decode(errors='replace'))
                        zip_members += 1
    check(not sensitive_hits, 'Credential/local-path scan has findings requiring review')
    rds_paths = {str(p.relative_to(DOCS)) for p in DOCS.rglob('*')
                 if p.is_file() and p.suffix.lower() == '.rds'}
    check(rds_paths == ALLOWED_RDS, 'Only explicitly linked small RDS downloads are allowed')
    for name in rds_paths:
        check((DOCS / name).stat().st_size < 1_000_000, f'RDS size limit exceeded: {name}')
    large = [str(p.relative_to(DOCS)) for p in DOCS.rglob('*')
             if p.is_file() and p.stat().st_size > 20_000_000]
    check(not large, 'Public package includes an unexpected large binary')
    check(build.get('source_files_changed') == 0, 'Source study preservation failed')
    check(build.get('render_exit_code') == 0, 'Clean management render failed')
    check(build.get('model_fits_rerun') == 0, 'Publication reran scientific models')
    result = dict(
        passed=not errors, html_pages=len(pages), unchanged_linked_downloads=unchanged_downloads,
        original_reports_with_verified_text_scripts_images=len(content_manifest), checked_local_links=checked_links,
        checked_html_anchors=checked_anchors, images_with_checked_alternatives=checked_images,
        pages_with_shared_navigation=checked_navigation, management_figures=7,
        management_tables=10, management_cited_sources=12, management_lightboxes=7,
        embedded_management_figures_match=embedded_images == expected_images,
        text_files_scanned=scanned_files, archive_text_members_scanned=zip_members,
        credential_or_local_path_findings=sensitive_hits,
        allowed_small_rds_downloads=sorted(rds_paths), files_over_20MB=large,
        source_files_preserved=build.get('source_files_preserved'),
        clean_management_render=build.get('clean_management_render'),
        model_fits_rerun=build.get('model_fits_rerun'), errors=errors,
        manual_accessibility_scope='Browser navigation and figure expansion require a separate live check; screen-reader testing remains pending.')
    (PUBLICATION / 'site_validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))
    if errors:
        raise SystemExit(1)

if __name__ == '__main__':
    main()
