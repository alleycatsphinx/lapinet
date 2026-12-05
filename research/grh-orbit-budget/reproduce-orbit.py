#!/usr/bin/env python3
"""Rebuild and audit the orbit-budget research from pinned source.
Requires Python 3, elan/Lean, and network access for missing dependencies.
Use --local to skip the upstream build ONLY when it is already complete.
"""
import argparse
import hashlib
from pathlib import Path
import re
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
LEAN = ROOT / "grh-compact"
BUILD = LEAN / ".lake/build/lib/lean"
ALLOWED = {"propext", "Classical.choice", "Quot.sound"}
AUDIT = re.compile(r"^'([^'\n]+)' (?:depends on axioms:\s*\[([^\]]*)\]|does not depend on any axioms)", re.M)
EXPECTED = re.compile(r"^#print axioms (\S+)\s*$", re.M)
IMPORT = re.compile(r"^import (\S+)\s*$", re.M)
def run(args):
    print("+", *map(str,args), flush=True)
    r = subprocess.run(args, cwd=LEAN, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    print(r.stdout, end="", flush=True)
    if r.returncode:
        raise SystemExit(r.returncode)
    return r.stdout
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--local", action="store_true", help="Reuse already built upstream modules")
    parser.add_argument("--cache", action="store_true", help="Fetch Mathlib cache before upstream build")
    parser.add_argument("--plan", action="store_true", help="Print ordered modules without building")
    args = parser.parse_args()
    sources = {p.stem:p for p in LEAN.glob("Orbit*.lean")}
    ordered, active, done = [], set(), set()
    def visit(name):
        if name in done: return
        if name in active: raise ValueError("Import cycle: "+name)
        active.add(name)
        for dep in IMPORT.findall(sources[name].read_text()):
            if dep.startswith("Orbit"):
                visit(dep)
        active.remove(name)
        done.add(name)
        ordered.append(name)
    for name in sorted(sources): visit(name)
    if args.plan:
        print("\n".join(ordered))
        return
    if not args.local:
        if args.cache: run(["lake","exe","cache","get"])
        run(["lake","build","+New.Main","+Mathlib"])
    BUILD.mkdir(parents=True,exist_ok=True)
    checked = set()
    for name in ordered:
        p = sources[name]
        expected = EXPECTED.findall(p.read_text())
        out = run(["lake","env","lean","--tstack=400000","-o",str(BUILD/(name+".olean")),p.name])
        got = AUDIT.findall(out)
        if sorted(n for n,_ in got)!=sorted(expected):
            raise SystemExit("Missing/unexpected audit declarations: "+name)
        for n, axs in got:
            if not set(x.strip() for x in axs.split(",") if x.strip()) <= ALLOWED:
                raise SystemExit("Unexpected axioms: "+n+": "+axs)
            checked.add(n)
        if "sorryAx" in out or re.search(r"declaration uses 'sorry'",out):
            raise SystemExit("Unfinished proof: "+name)
        print("SHA256", hashlib.sha256(p.read_bytes()).hexdigest(),p.name,flush=True)
    print(f"PASS: {len(checked)} distinct audited declarations across {len(ordered)} modules")
if __name__=="__main__":
    main()
