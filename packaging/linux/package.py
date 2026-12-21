"""Assemble the Linux preview after embedding the workbench in the static build.

Build from a clean standalone checkout with the Node version in .nvmrc.
For a local candidate, fetch the exact commit into an empty repository with
--no-tags --depth=1. Some SBOM tools resolve the main worktree's HEAD in a
linked checkout. Use the same cyclonedx-gomod executable for byte comparisons.
    (cd frontend && npm ci --ignore-scripts && npm run build)
    cp -R frontend/dist/* cmd/helixweave/dist/
    bash scripts/ci/go_static.sh
    python3 packaging/linux/package.py . "$RUNNER_TEMP" "$OUTPUT_DIR"
"""
import gzip
import hashlib
import io
import json
from pathlib import Path
import subprocess
import sys
import tarfile

kit = Path(__file__).resolve().parent
repo, build, out = (Path(p).resolve() for p in sys.argv[1:])
binary = build / 'helixweave'
def run(*args):
    return subprocess.check_output(args, cwd=repo).decode().strip()

def digest(data):
    return hashlib.sha256(data).hexdigest()

info = json.loads(run(binary, 'version', '--json'))
rev = info["revision"]
timestamp = int(run('git', 'log', '-1', '--format=%ct'))
tree = run("git", "rev-parse", "HEAD^{tree}")
assert rev == run("git", "rev-parse", "HEAD") and not run("git", "status", "--porcelain")
name = 'HelixWeave-candidate-' + rev[:8] + '-linux-amd64'
buildinfo = (build / 'buildinfo.txt').read_text()
assert 'vcs.modified=false' in buildinfo and 'vcs.revision='+rev in buildinfo
sbom = (build / 'sbom-1.cdx.json').read_bytes()
assert sbom == (build / 'sbom-2.cdx.json').read_bytes()
if json.loads(sbom)["metadata"]["component"]["version"] != info["version"]:
    raise SystemExit("SBOM application version differs from CLI. Rebuild in a clean standalone checkout.")

def guide(name):
    # The guides move from packaging/linux/ to the archive root.
    text = (kit / name).read_text(encoding='utf-8')
    return text.replace('](../../packs/', '](packs/').replace('@ID@', rev[:8]).encode()

author_skill = 'skills/helixweave-author/SKILL.md'
files = {
    author_skill:(repo/'internal/httpapi'/author_skill).read_bytes(),
    'helixweave':binary.read_bytes(), 'LICENSE':(repo / 'LICENSE').read_bytes(),
    'licenses/frontend.txt':(repo / 'frontend/notices/THIRD_PARTY_NOTICES.txt').read_bytes(),
    'licenses/go/LICENSE':(Path(run('go','env','GOROOT'))/'LICENSE').read_bytes(),
    'go.cdx.json':sbom,
    'buildinfo.txt':('helixweave: '+buildinfo.split(': ',1)[1]).encode(),
    'version.json':(json.dumps(dict(info,tree=tree,channel='local-candidate'),indent=2)+'\n').encode(),
    'SITE.md':guide('SITE.md'),
    'GUIDE.md':guide('GUIDE.md'),
    'start-site':(kit/'start-site').read_bytes(),
    'prepare-git-source':(kit/'prepare-git-source').read_bytes(),
    'example.tsv':(kit/'example.tsv').read_bytes(),
    'README.md':guide('README.md'),
}
# Source-only Go builds embed just .keep and return 404 at /login.
index = repo / 'cmd/helixweave/dist/index.html'
if not index.is_file() or not index.stat().st_size or index.read_bytes() not in files['helixweave']:
    raise SystemExit('Missing embedded workbench. Stage frontend/dist in cmd/helixweave/dist before building the Go binary.')
deps = [line.split()[1] for line in buildinfo.splitlines() if line.strip().startswith('dep\t')]
lines = run('go','list','-m','-f','{{.Path}}@{{.Version}} {{.Dir}}',*deps).splitlines()
for line in lines:
    component, folder = line.split(" ",1)
    assert (Path(folder)/'LICENSE').is_file()
    for f in Path(folder).glob('LICENSE*'):
        files[f'licenses/{component}/{f.name}'] = f.read_bytes()
locks = {'COUNT': 'sample-count', 'BULK': 'bulk-rnaseq',
         'HITRAC': 'hitrac-preprocess', 'ENCODE': 'encode-chipseq'}
executables = {'helixweave', 'start-demo', 'start-site', 'prepare-git-source'}
test_dir = 'packs/bulk-rnaseq/site/test'
# The generator needs pinned audit files from the source tree. Ship its output.
source_only = {f'{test_dir}/{p}' for p in ('task_candidate.py', 'check_tasks.py', 'testdata/tasks_test.go')}
for row in run('git','ls-files','--stage','--',*(f'packs/{pack}' for pack in locks.values())).splitlines():
    index, k = row.split('\t', 1)
    mode, _, stage = index.split()
    assert mode in ('100644', '100755') and stage == '0'
    if k not in source_only and not k.endswith('/README.md'):
        assert not (repo/k).is_symlink()
        files[k] = (repo/k).read_bytes()
        if mode == '100755':
            executables.add(k)
files[f'{test_dir}/task-candidate.json'] = subprocess.check_output(
    [sys.executable, '-IB', f'{test_dir}/task_candidate.py'], cwd=repo)
script = (kit/'start-demo').read_text()
for key,pack in locks.items():
    mark = f'@{key}_LOCK@'
    assert script.count(mark)==1
    script = script.replace(mark, digest(files[f'packs/{pack}/pack.lock.json']))
assert '_LOCK@' not in script
files['start-demo'] = script.encode()
files['SHA256SUMS'] = ''.join(f'{digest(files[path])}  {path}\n' for path in sorted(files)).encode()
archive = out / (name+'.tar.gz')
with archive.open('xb') as raw, gzip.GzipFile(filename='',fileobj=raw,mode='wb',mtime=0,compresslevel=6) as gz, tarfile.open(mode='w|',fileobj=gz) as tar:
    for path,data in sorted(files.items()):
        detail = tarfile.TarInfo(f'{name}/{path}')
        detail.mode = 0o755 if path in executables else 0o644
        detail.mtime = timestamp
        detail.size = len(data)
        tar.addfile(detail,io.BytesIO(data))
print(digest(archive.read_bytes()),archive.name,archive.stat().st_size)
