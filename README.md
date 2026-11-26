# FE Analysis Courses

Two free, hands-on courses on finite element analysis.

| Course | Lessons | Time | What you learn |
|---|---|---|---|
| 1. Linear FE Analysis | 8 | About 100 minutes | Springs, assembly, the weak form, shape functions, Gauss points, locking, convergence, and a micro-FE model of bone |
| 2. Nonlinear FE Analysis | 8 | About 105 minutes | Newton's method, load steps, large rotations, snap-through, hyperelasticity, plasticity and contact |

Each lesson has an explainer character, Elle, interactive labs that run small FE solvers in the browser, and Python boxes whose output was produced by running them.

## Open the courses

Online: https://khislatjon.github.io/fe-analysis-courses/

Offline: open `START HERE.html` in a web browser. Everything works offline, apart from the web fonts.

## Rebuild after editing

The lesson sources are in `source/`. After editing them, run:

```bash
python3 source/build.py
```

`python3 source/build.py --art` builds a flat copy in `source/dist_art/` for publishing as a single claude.ai artifact.

| Folder | Contents |
|---|---|
| `source/shared` | The FE engine (`fe.js`), browser helpers and the stylesheet |
| `source/linear`, `source/nonlinear` | The lessons of each course |
| `source/home` | The home page |
| `source/checks` | Checks that compare the engine with an independent Python version, and run every Python box |

## Checks

```bash
cd source/checks && python3 ref_linear.py > ref_linear.json && python3 ref_nonlinear.py > ref_nonlinear.json
node test_fe.js && node test_nonlinear.js && python3 run_py_boxes.py
```

They need Node, Python 3, NumPy and SciPy.

## Notes

The theory follows standard FE textbooks. Material and bone numbers in the labs are made up for teaching. Notes about specific software come from general knowledge and were not checked against official documentation.
