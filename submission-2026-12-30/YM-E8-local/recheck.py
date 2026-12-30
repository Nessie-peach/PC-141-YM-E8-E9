from pathlib import Path
from subprocess import check_output
from sys import executable, stdout

base = Path(__file__).resolve().parent
for name in ("verify_bounds.py", "verify_geometry.py", "verify_scales.py"):
    stdout.buffer.write(check_output([executable, "-I", "-B", str(base / name)], cwd=base))
