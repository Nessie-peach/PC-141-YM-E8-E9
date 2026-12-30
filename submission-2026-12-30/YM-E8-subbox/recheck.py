from pathlib import Path
from subprocess import check_output
from sys import executable, stdout

base = Path(__file__).resolve().parent
for name in ("verify_bounds.py", "verify_wilson.py", "verify_marginal.py"):
    result = check_output([executable, "-I", "-B", str(base / name)], cwd=base)
    stdout.buffer.write(result)
