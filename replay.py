"""Check the package files and reproduce both endpoint tables."""
from pathlib import Path
import argparse, contextlib, hashlib, io, json, re, runpy

if not __debug__:
    raise RuntimeError("Run Python with assertions enabled.")
base = Path(__file__).resolve().parent

def integrity():
    files = json.loads((base/"SHA256.json").read_text(encoding="utf-8"))
    required = {"paper.tex","paper.pdf","Five_readings.html","README.md",
                "notes/THREE_FINITE.md","verify/three_finite.py",
                "verify/three_second.py","replay.py"}
    if set(files) != required:
        raise SystemExit("Incorrect inventory.")
    for f in sorted(files):
        if hashlib.sha256((base/f).read_bytes()).hexdigest()!=files[f]:
            raise SystemExit("Digest mismatch in "+f)
    print("Verified",len(files),"files")

def read(f):
    return (base/f).read_text(encoding="utf-8")

def execute(name):
    stream=io.StringIO()
    with contextlib.redirect_stdout(stream):
        runpy.run_path(str(base/"verify"/name),run_name="__main__")
    log=stream.getvalue()
    if not log.splitlines()[-1].startswith("PASS"):
        raise ValueError("Unexpected result")
    print(name,log.splitlines()[-1])
    return log

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--both",action="store_true",help="also run the Arb cross-check")
    opt=p.parse_args()
    integrity()
    log=execute("three_finite.py")
    pairs=re.findall(r"^x endpoint times 10\^26 (\d+) (\d+)$",log,re.M)
    assert len(pairs)==8 and all(int(b)==int(a)+1 for a,b in pairs)
    nums=[a for a,b in pairs]
    assert all(int(nums[i])+1<int(nums[i+1]) for i in range(7))
    assert re.findall(r"\\texttt\{(\d{25})\}",read("paper.tex"))==nums
    assert re.findall(r"(?<!\d)(\d{25})(?!\d)",read("notes/THREE_FINITE.md"))==nums
    b=json.loads(re.search(r"^const raw = (.*);$",read("Five_readings.html"),re.M)[1])
    assert [v for item in b for interval in item["bounds"] for v in interval]==nums
    assert len(re.findall("^c ",log,re.M))==4
    assert max(map(int,re.findall(r"contraction norm upper /10000 (\d+)",log)))<480
    if opt.both:
        log=execute("three_second.py")
        assert re.findall(r"^edge (\d+)$",log,re.M)==nums
        assert re.findall(r"^offsets [AB] (.+)$",log,re.M)==[" ".join(x["g"]) for x in b]
    for label,a,d in zip(("A1","A2","B1","B2"),nums[::2],nums[1::2]):
        print(label,"lower integers",a,d)
    print("PASS all eight endpoint brackets")

if __name__=="__main__":
    main()
