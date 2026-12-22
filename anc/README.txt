Ancillary files for
A. Hewitt, Nothing stands alone: quantum kinematics from sequences of answers (2026).

The script's docstring gives the details.

  kinematics_check.py       checks lemmas, formulas and examples of the paper in exact arithmetic,
                            mostly on random data: over Q, Q(i), the rational quaternions and the
                            rational octonions.
  kinematics_check_run.txt  the recorded output of the script, without and with --mutate.

Statement map

  Section 2.1, equation (2.1)      A1.
  Section 2.2, assumption (1)      A2.
  Section 3, equation (3.1)        A3: what a no leaves.
  Corollary 6                      A4.
  Section 6, interference          A5: the bound on what asking changes.
  Lemma 9                          B1 to B3.
  Theorem 3 over R, C and H        C1: every number but 0 is an amplitude, up to a positive factor; C2: the
                                   amplitudes of products and of exchanged pairs, and (4.1); C3: the table,
                                   with the excursion of the proof over H.
  Theorem 3 over O                 D1: two noes in coordinates; D2: the excursion of the proof.
  Proposition 4                    E1: the partner in the proof.
  Proposition 5(b), Remark 10      E2: the rule for the probabilities, for a qubit beside another system and
                                   for five reflections; E3: the space that their products span.
  Proposition 5(c)                 E4.
  Theorem 2(b)                     E5: numbers that are possible for pairs of states alone; G3: the chain law
                                   for pairs of states.
  Section 6, source of (1)         F1: a sequence here and the partners elsewhere; F2: the four probabilities.
  Section 7                        G1: without (1); G2: without (2).
  Theorems 1 and 2(a),
  Proposition 11                   not checked: the script runs on finite samples and tests no proof.

The script uses exact arithmetic and needs only the Python 3 standard library. Run it from this
folder:

  python3 -I -B kinematics_check.py
  python3 -I -B kinematics_check.py --mutate

With --mutate it also runs twelve altered versions of the claims it checks: the chain law for an answer
that can follow both answers, (3.1) for a state that does not exclude b, questions that never make a
difference, the bound on what asking changes without its factor 2, projections that do not commute taken
as questions without order, equal amplitudes for exchanged pairs over C, interchanged factors and the no
to b as an excursion that turns every pair round over H, equal states for exchanged pairs over O, the
wrong sign in Proposition 5(b), the partners elsewhere in the same order, and the chain law in the
example without (1). Each must be detected; the
recorded run includes this.
