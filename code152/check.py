"""Run each calculation and match the supplied reference text."""
import subprocess
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Enable assertions by removing -O or PYTHONOPTIMIZE.")
root = Path(__file__).resolve().parent
for name in ['algebra', 'branches', 'quadratic', 'cube', 'tiles', 'parity', 'cubic', 'reflections']:
    result = subprocess.run([sys.executable, "-B", name+".py"], cwd=root,
                            check=True, text=True, stdout=subprocess.PIPE)
    reference = (root / (name+".txt")).read_text(encoding="ascii")
    if name == 'reflections':
        reference = reference.split(chr(10), 1)[1]
    if result.stdout != reference:
        raise RuntimeError("Reference mismatch for "+name)
    print(name+": passed")
