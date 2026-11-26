"""Build both FE courses and the home page.
python3 build.py         -> the site in the repo root (open START HERE.html, or serve with GitHub Pages)
python3 build.py --art   -> a flat folder, dist_art/, for publishing as one claude.ai artifact
Needs Python 3 only."""
import html, re, sys
from pathlib import Path

SRC = Path(__file__).resolve().parent
ROOT = SRC.parent
ART = "--art" in sys.argv
COURSES = [
    ("linear", "1 Linear FE Analysis", "lin", "Linear FE Analysis", [
        ("1_spring_chain", "The Spring Chain"), ("2_big_matrix", "Building the Big Matrix"), ("3_fair_test", "The Fair Test"),
        ("4_shape_functions", "Shape Functions"), ("5_into_2d", "Into 2D"), ("6_too_stiff_beam", "The Too-Stiff Beam"),
        ("7_how_fine", "How Fine Is Fine Enough?"), ("8_scan_to_stiffness", "From Scan to Stiffness")]),
    ("nonlinear", "2 Nonlinear FE Analysis", "non", "Nonlinear FE Analysis", [
        ("1_when_linear_lies", "When Linear Lies"), ("2_newton", "Newton's Tangent Steps"), ("3_small_steps", "Small Steps"),
        ("4_spinning_square", "The Spinning Square"), ("5_snapping_arch", "The Snapping Arch"), ("6_rubber", "Rubber and Soft Tissue"),
        ("7_bone_yields", "When Bone Yields"), ("8_touching", "Touching Surfaces")]),
]
ELLE = ('<svg viewBox="0 0 74 74" aria-hidden="true"><path d="M12 18 60 10 66 58 8 62Z" fill="#7fd8b8" stroke="#1d7a5c" stroke-width="3" stroke-linejoin="round"/>'
        '<path d="M12 18 66 58M60 10 8 62" stroke="#1d7a5c" stroke-width="1.2" stroke-dasharray="3 4" opacity=".45"/>'
        '<circle cx="12" cy="18" r="5" fill="#1d2b4a"/><circle cx="60" cy="10" r="5" fill="#1d2b4a"/><circle cx="66" cy="58" r="5" fill="#1d2b4a"/><circle cx="8" cy="62" r="5" fill="#1d2b4a"/>'
        '<circle cx="28" cy="32" r="6" fill="#fff"/><circle cx="45" cy="30" r="6" fill="#fff"/><circle cx="29" cy="33" r="2.8" fill="#1d2b4a"/><circle cx="46" cy="31" r="2.8" fill="#1d2b4a"/>'
        '<path d="M27 45q10 7 20 -1" fill="none" stroke="#1d2b4a" stroke-width="2.6" stroke-linecap="round"/></svg>')
FONTS = '<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Baloo+2:wght@600;700&family=Nunito:wght@400;600;700;800&family=JetBrains+Mono:wght@400;500&display=swap">'
css, dom, fe = ((SRC / "shared" / f).read_text() for f in ("style.css", "dom.js", "fe.js"))
fe = fe[:fe.index("if (typeof module")]

def q(s): return s.replace(" ", "%20")

def links(course=None):
    """Where each link points, for the current build mode."""
    if ART:
        return {"home": "home.html", "map": lambda c: f"{c}-index.html", "lesson": lambda c, s: f"{c}-{s}.html"}
    if course is None:
        return {"home": "START%20HERE.html", "map": lambda c: q(dict((k[2], k[1]) for k in COURSES)[c]) + "/START%20HERE.html"}
    return {"home": "../START%20HERE.html", "map": lambda c: ("START%20HERE.html" if c == course else "../" + q(dict((k[2], k[1]) for k in COURSES)[c]) + "/START%20HERE.html"),
            "lesson": lambda c, s: (s + ".html") if c == course else "../" + q(dict((k[2], k[1]) for k in COURSES)[c]) + "/" + s + ".html"}

def expand(body, short=None):
    lk = links(short)
    body = re.sub(r"<elle>(.*?)</elle>", lambda m: f'<div class="vox">{ELLE}<div class="say e"><span class="who">Elle says</span>{m.group(1)}</div></div>', body, flags=re.S)
    body = re.sub(r'<real t="(.*?)">(.*?)</real>', lambda m: f'<div class="real"><div class="t">In real software &middot; {m.group(1)}</div><div>{m.group(2)}</div></div>', body, flags=re.S)
    def py(m):
        code, out = m.group(2).strip("\n").split("\n---\n")
        return f'<div class="py"><div class="tt">Try it in Python &middot; {m.group(1)}</div><pre>{html.escape(code)}</pre><div class="out">{html.escape(out)}</div></div>'
    body = re.sub(r'<py t="(.*?)">(.*?)</py>', py, body, flags=re.S)
    body = body.replace("@@HOME", lk["home"]).replace("@@LIN", lk["map"]("lin")).replace("@@NON", lk["map"]("non"))
    if short:
        body = re.sub(r'href="@(\w+)"', lambda m: f'href="{lk["map"](short) if m.group(1) == "index" else lk["lesson"](short, m.group(1))}"', body)
    return body

def asc(t):
    parts = re.split(r"(<script>.*?</script>)", t, flags=re.S)
    for i, p in enumerate(parts):
        parts[i] = "".join(c if ord(c) < 128 else "\\u%04x" % ord(c) for c in p) if p.startswith("<script>") else p.encode("ascii", "xmlcharrefreplace").decode()
    return "".join(parts)

def page(title, main, full):
    head = f'<title>{title}</title>\n<meta name="claude:viewport-fit-sides" content="cover">\n{FONTS}\n<style>\n{css}</style>\n'
    scripts = re.findall(r"<script>.*?</script>", main, flags=re.S)
    main = re.sub(r"<script>.*?</script>", "", main, flags=re.S)
    t = head + f"<main>\n{main}\n</main>\n" + (f"<script>\n{fe}\n{dom}\n</script>\n" + "".join(scripts) if scripts else "")
    if full:
        t = ('<!doctype html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n<meta name="viewport" content="width=device-width, initial-scale=1, viewport-fit=cover">\n'
             + t.replace("</style>\n", "</style>\n</head>\n<body>\n", 1) + "</body>\n</html>\n")
    t = asc(t); assert t.isascii()
    return t

out_root = SRC / "dist_art" if ART else ROOT
out_root.mkdir(exist_ok=True)
for key, folder, short, ctitle, lessons in COURSES:
    lk = links(short); n = len(lessons)
    for i, (stem, title) in enumerate([("index", ctitle)] + lessons):
        if not (SRC / key / "lessons" / f"{stem}.html").exists():
            print("missing, skipped:", key, stem); continue
        body = expand((SRC / key / "lessons" / f"{stem}.html").read_text(), short)
        if i == 0:
            top = f'<nav class="top"><a href="{lk["home"]}">&larr; All courses</a></nav>'; bot = ""
        else:
            top = f'<nav class="top"><span><a href="{lk["map"](short)}">&larr; Course map</a> &middot; <a href="{lk["home"]}">All courses</a></span><span>Lesson {i} of {n}</span></nav>'
            prev = f'<a href="{lk["lesson"](short, lessons[i - 2][0])}">&larr; {lessons[i - 2][1]}</a>' if i > 1 else f'<a href="{lk["map"](short)}">&larr; Course map</a>'
            nxt = f'<a href="{lk["lesson"](short, lessons[i][0])}">Next: {lessons[i][1]} &rarr;</a>' if i < n else f'<a href="{lk["home"]}">Finish: back to all courses &rarr;</a>'
            bot = f'<nav class="next">{prev}{nxt}</nav>'
        t = page(title, f"{top}\n{body}\n{bot}", True)
        if ART:
            (out_root / f"{short}-{stem}.html").write_text(t)
        else:
            d = out_root / folder; d.mkdir(exist_ok=True)
            (d / ("START HERE.html" if stem == "index" else f"{stem}.html")).write_text(t)
        print(short, stem, round(len(t) / 1024), "KB")
home = expand((SRC / "home" / "home.html").read_text())
if ART:
    (out_root / "index.html").write_text(page("FE Analysis Courses", home, False))
    (out_root / "home.html").write_text(page("FE Analysis Courses", home, True))
else:
    for name in ("START HERE.html", "index.html"):
        (out_root / name).write_text(page("FE Analysis Courses", home, True))
print("Built", out_root)
