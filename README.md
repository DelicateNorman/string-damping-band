# Two point dampers for a fixed string at increasing bandwidth

Read [the note](proof.pdf) for the equations, proposed limit theorem, open question and references. The comparison is between the unrestricted and common-node design rules. The checks below certify individual lower and upper bounds. An answer needs a global comparison.

## Reproduce

Run `sh run.sh` in this directory. Compare with [output.txt](output.txt). Tested with Python 3.12.3, python-flint 0.9.0 and SymPy 1.14.0. Last-place enclosures may depend on the library version. For the optional illustration use `python3 figure.py` with NumPy and Matplotlib. Compile `proof.tex` with pdfLaTeX and the included PNG (TeX Live with newtx).

## Candidate format

Run `python3 -B check.py layout.json` on a general trial in this format. Use exactly the four named keys in [the example](layout.json). All scalar inputs are strings of rational numbers accepted by Python Fraction. In particular, decimal strings represent exact rationals.

- `lengths` gives x, y, z in order, each at least 1/5 and summing to one.
- `scale` gives the positive limiting damping ratio A.
- `target` gives the proposed positive strict lower bound.
- `basis` is the matrix of determinant +1, stored as three rows. Its columns generate the lattice in (u, v, t) coordinates.

Success prints the tail parameter T and the number of cubics tested up to inversion. This checks the open slab |t| < 1, excluding the zero vector. With no argument the script checks the provided planar benchmark and additionally requires the block basis diag(G, 1). A failure can also result from insufficient precision. Time can grow rapidly for skew bases or narrow margins below the pair cap. There is no test of optimality.

## Other checks

- `algebra.py` checks determinant identities and the scalar optimization in Sections 9–11.
- `roots.py` independently checks the specific planar benchmark by complex root isolation. It uses its own index box and the local scalar transfer expansion.
- `exact.py` checks five finite strings, with columns Q, a, c, 1000 times the damping, and the scaled rate for N = Q − 1. It assumes a nonzero constant coefficient and isolatable simple roots after removing Z = 1. It excludes damping 2 because the polynomial then has a zero at Z = 0. That damping is physically allowed.
- `controls.py` tests invalid, unsupported or losing trials and one valid oblique basis.
- `audit.md`, `log.md` and `actions.jsonl` record scope, development and selected intermediate steps.

## Revision for the cylinder theorem

![Two different geometries of the forbidden sets](domains.png)

Sections 14–19 apply the classical convex-cylinder theorem, prove two tight fixed-design enclosures and exhibit a design for which even the best single convex subset gives a weaker bound than the full planar problem.

- [cylinder.py](cylinder.py) uses [caps.json](caps.json). Each row specifies x = z, A, a, a strict lower level, a strict upper level and b, in order. The coordinate map and parabolic domain are defined in Section 15. The two tests combine the existing lower-bound checker with a new upper test. [cap_controls.py](cap_controls.py) rejects ten erroneous claims.
- [obstruction.py](obstruction.py) checks [two conflicting tests](obstruction.json). For each lattice the listed exceptions are integer coordinates relative to its two generators. The program requires each exception to fail the desired decay, all other points to pass and the four midpoints to pass. The default invocation also runs ten negative controls.
- [cover.py](cover.py) checks that the full planar problem fails at the second design of the illustration at threshold 3.79488. The count includes both internal nodes and discarded leaves. All checks use the input files in this directory.
- [domains.py](domains.py) regenerates the illustration. [Revision record](revision.jsonl) contains selected additional technical inputs.

## Credit and reuse

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, checks, programming, graphics and writing.

Original text, data and figures are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Code is licensed under [Apache-2.0](https://www.apache.org/licenses/LICENSE-2.0).
