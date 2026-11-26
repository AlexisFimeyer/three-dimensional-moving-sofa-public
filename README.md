# Volume bounds for the three-dimensional moving sofa

In this paper I study the largest connected rigid body that can pass through a unit-square corridor with two perpendicular right-angle turns. For clear middle length four, I construct a body of volume at least 1.928926863137 and prove an upper bound of 2√2 − 353/10000.

[Read the paper](paper/moving-sofa.pdf) · [LaTeX source](paper/moving-sofa.tex) · [Verification record](certificate.txt)

## Reproduce the results

Run from the repository root with Python 3 and a C++17 compiler. The verifier checks the SHA-256 digest of the baseline pose file (`baseline.npy`, from Shane Fan's release, CC BY 4.0) against `SHA256SUMS` before use.

```sh
python3 retied_screw/verify.py            # quick 4096-grid check and witness
python3 retied_screw/verify.py 16384      # full run reproducing the paper's lower bound
python3 retied_screw/verify.py --strips-only
python3 paper/check-upper.py              # rational-arithmetic checks of the upper-bound proof
```

The first turn's pose table is `retied_screw/turn.csv`; `retied_screw/enclose.cpp` is the C++17 enclosure verifier that `verify.py` compiles and runs. `certificate.txt` records the exact integer counts behind the certified volume.

To build the paper with LaTeX:

```sh
cd paper
latexmk -pdf moving-sofa.tex
```

[Motion data, attribution, and verifier details](retied_screw/README.md)
