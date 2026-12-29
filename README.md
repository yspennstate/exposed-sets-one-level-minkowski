# One level of exposed sets decides finite convexification

Zenodo: [doi:10.5281/zenodo.24593317](https://doi.org/10.5281/zenodo.24593317) (all versions).

Yitzchak Shmalo, Einstein Institute of Mathematics, The Hebrew University of Jerusalem.

M. Meyer (Finite convexification by Minkowski summation, arXiv:2610.26744) characterized when A + λK is convex for
some finite λ, for A compact and K compact and convex, by a uniform covering condition at every level of the iterated
exposed sets, and asked whether the first level suffices; he proved that it does when K and conv A are polytopes. This
note shows that the first level suffices in general, gives the explicit scale max{R_0, (m+1) n! M}, and computes the
threshold exactly when K and all its iterated exposed faces are centrally symmetric. An example with a triangle shows
that the symmetric formula fails in general.

## Contents

- `paper/main.tex`, [`paper/main.pdf`](paper/main.pdf) ([Zenodo version](https://doi.org/10.5281/zenodo.24593318)): the paper (amsart, compiled with pdflatex).
- `code/check_examples.py`: checks, in exact rational arithmetic, the convexity thresholds and the values or bounds of
  R_0 in Examples 5.1 and 5.2 and the tie in Remark 5.3. Standard library only: `python3 code/check_examples.py`.
- `check_output.txt`: the output of that run.
- `SHA256SUMS`: sha256 of each file above.
