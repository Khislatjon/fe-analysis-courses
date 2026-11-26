"""Run every "Try it in Python" box in the lessons and check that it prints exactly the output the lesson shows.
Run: python3 run_py_boxes.py"""
import re, subprocess, sys
from pathlib import Path

bad = 0
for f in sorted(Path(__file__).resolve().parent.parent.glob("*/lessons/*.html")):
    for title, body in re.findall(r'<py t="(.*?)">(.*?)</py>', f.read_text(), flags=re.S):
        code, want = body.strip("\n").split("\n---\n")
        got = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
        ok = got.returncode == 0 and got.stdout.rstrip("\n") == want.rstrip("\n")
        bad += not ok
        print(("ok   " if ok else "FAIL ") + f"{f.parent.parent.name}/{f.name}: {title}")
        if not ok:
            print("  wanted:\n" + want + "\n  got:\n" + got.stdout + got.stderr)
print("All Python boxes match" if not bad else f"{bad} box(es) differ")
