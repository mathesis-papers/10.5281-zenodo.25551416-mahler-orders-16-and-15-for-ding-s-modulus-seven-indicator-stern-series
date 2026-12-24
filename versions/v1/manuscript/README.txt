Mahler orders 16 and 15 for Ding's modulus-seven indicator Stern series
Haobo Ma and Wenlin Zhang, 2026. CC BY 4.0.

Build from this directory with Tectonic 0.17.0
    tectonic note.tex
or run pdflatex note.tex twice. The bibliography is in note.tex.

Run the finite calculations with Python 3.8 or later
    python3 verify.py
Only the standard library is needed. The program compares the first 4096
digit vectors and outputs against the integer recurrence. It computes
det B modulo 103 (93) and the product of the 153 maximal minors of T(2)
modulo 103 (41). It also prints the two rows of signed minors in (5) at
h = 1, x = 2 modulo 103. Both rows end in 15.

Sections 2 and 3 give the transition argument for all indices and reduce
arbitrary coefficient degrees to the finite test. Section 4 derives both
equations. The three links on page 4 identify the Lean definitions and
proofs for the rational homogeneous case at h = 1. The proof of the
stronger independence statement uses (2) and (4).
