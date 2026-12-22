# Nothing stands alone: quantum kinematics from sequences of answers

Alastair Hewitt (antÉ – Institute for Research in Anticipatory Systems), version 1.0, in preparation.

This repository holds the paper and the script that accompanies it:

- `chain_law_kinematics.tex`: the LaTeX source, a single file in the class `amsart` with no external figures;
- `chain_law_kinematics.pdf`: the compiled paper;
- `anc/`: the ancillary script and its recorded runs; `anc/README.txt` says what the script checks, maps the statements of the paper to it, and gives the commands;
- `sn/`: the same paper in the Springer Nature journal template, generated from the source by `sn/make_sn.py`; `sn/README.md` explains how.

An observer puts questions, one after another, that are answered yes or no. Given is the probability of every sequence of answers and nothing else: no space, no logic of propositions, no mixtures, no symmetry, no dimension and no second system. Three things are assumed. (1) If the no to a question is never followed by some later answer, putting the question makes no difference to that answer. (2) Every state can be asked for: some answer is certain in it and in no other state. (3) Nothing stands alone: every open question has a partner, another question that can be put before or after it and whose answer can tell the answer to it; and the order of two noes can matter in a way that no further noes undo. The paper proves that this holds if and only if the answers are projections on a complex Hilbert space of dimension at least three, among them the projection on every state, the states are dense, and the probability of a sequence is the squared length of what its projections, one after the other, leave of a unit vector. Each assumption has its share. Where three states exclude one another, (1) and (2) give a space over the real numbers, the complex numbers or the quaternions, or the octonion plane. The order of two noes singles out the complex numbers. And the qubit shows why nothing may stand alone. By itself it has no law, and its probabilities are almost arbitrary. A single question elsewhere, indifferent to it, gives it the rule cos²(θ/2). One consequence is a general law: an answer that could not have been otherwise, given what comes before and after it, makes no difference.

The paper builds on *Transition probabilities with the chain law fix the scalars of a Hermitian space*, version 2.2 ([ajhewitt/chain-law-hermitian](https://github.com/ajhewitt/chain-law-hermitian), [doi:10.5281/zenodo.25033266](https://doi.org/10.5281/zenodo.25033266)), *Transition probabilities on orthocomplemented projective planes*, version 2.2 ([ajhewitt/chain-law-planes](https://github.com/ajhewitt/chain-law-planes), [doi:10.5281/zenodo.25033319](https://doi.org/10.5281/zenodo.25033319)), and *A trichotomy for the chain law on orthocomplemented projective planes*, version 1.0 ([ajhewitt/chain-law-trichotomy](https://github.com/ajhewitt/chain-law-trichotomy), [doi:10.5281/zenodo.25506379](https://doi.org/10.5281/zenodo.25506379)), and cites them by the numbers of those versions.

## Running the check

The script checks lemmas, formulas and examples of the paper, mostly on random data; it does not test the proofs. It needs Python 3 and only the standard library, and all arithmetic is exact:

```
cd anc
python3 -I -B kinematics_check.py
python3 -I -B kinematics_check.py --mutate
```

The script ends by reporting whether its checks passed, and `anc/kinematics_check_run.txt` holds the recorded runs.

## Building the PDF

Run `pdflatex chain_law_kinematics.tex` three times, for the references. The source uses the class `amsart` and the packages `fontenc`, `inputenc`, `lmodern`, `amsmath`, `amssymb`, `amsthm`, `booktabs`, `geometry` and `hyperref`, all part of the standard LaTeX distributions.

## Versions

This is version 1.0, in preparation. [`CHANGES.md`](CHANGES.md) will list the changes between versions. Each release is archived on Zenodo.

## Licence

The paper and the script are licensed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0); see [`LICENSE.md`](LICENSE.md).

The class file `sn/sn-jnl.cls` is Springer Nature's and is distributed under the LaTeX Project Public License 1.3c; it is not covered by this licence.

## Contact

Alastair Hewitt, hewitt@ante.institute, ORCID [0009-0005-0373-993X](https://orcid.org/0009-0005-0373-993X).
