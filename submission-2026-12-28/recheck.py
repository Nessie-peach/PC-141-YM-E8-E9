"""Replay the exact recorded checks without modifying the research files."""
from pathlib import Path
import hashlib, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
root = Path(__file__).resolve().parent
names = 'response reflection cumulant slab shared trajectory start volume switch optimal'.split()
paths = [p for n in names for p in sorted((root / ('YM-E8-' + n)).glob('verify_*.py'))]
def run(p):
    out = p.parent / (p.stem.removeprefix('verify_') + '_output.txt')
    assert out.is_file(), out
    r = subprocess.run([sys.executable, '-I', '-B', p.name], cwd=p.parent, capture_output=True, timeout=240)
    assert r.returncode == 0, (str(p.relative_to(root)), r.stderr.decode(errors='replace'))
    assert r.stdout == out.read_bytes(), str(p.relative_to(root))
    return str(p.relative_to(root)), str(len(r.stdout)), hashlib.sha256(r.stdout).hexdigest()
with ThreadPoolExecutor(max_workers=3) as ex:
    result = list(ex.map(run, paths))
for x in result:
    print('\t'.join(x))
assert len(result) == 35
print('TOTAL 35/35 exit zero; output matches byte for byte.')
