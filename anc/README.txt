Ancillary files for
A. Hewitt, Quantum kinematics from sequences of answers (2026).

The script's docstring gives the details.

  kinematics_check.py       checks lemmas, formulas and examples of the paper in exact arithmetic,
                            mostly on random data: over Q, Q(i), the rational quaternions and the
                            rational octonions.
  kinematics_check_run.txt  the recorded output of the script, without and with --mutate.

Statement map

  Section 2.1, equation (2.1)      A1.
  Section 2.2, assumption (1)      A2, with the chain law in the form of Lemma 7.
  Section 3, equation (3.1)        A3: what a no leaves.
  Lemma 8(e) and (f)               C1.
  Section 4, (4.2) to (4.5)        C2.
  Lemmas 9, 10 and 11              C3; C4, with the formula in the proof; C5.
  Section 5, (5.3) and (5.4)       C6.
  Lemma 12, the proof              C10: the maps J_w, at one state, over R, C, H and O.
  Theorem 2(b), assumption (2)     C7: the table, over R, C, H and O, with round trips that begin alike and
                                   in one state.
  Lemmas 12, 13 and 14 over C      C8: J, (6.1), and that J commutes with the round trips of other planes; the
                                   Born rule from the changes and J.
  Appendix B                       C9: G_h B_v = B_v' for four states over H; D1: equation (B.2) over O.
  Lemma 16                         B1 to B3.
  Proposition 3                    E1: the partner in the proof; E2: questions without order agree in some state.
  Proposition 4(a), Remark 17      E3: the rule for the probabilities, for a qubit beside another system and
                                   for five reflections, and the space that their products span.
                                   E6: the formula for two answers, (7.1), in the proof.
  Proposition 4(b)                 E4.
  Theorem 2(c)                     E5: numbers that are possible for pairs of states alone; G3: the chain law
                                   for pairs of states.
  Corollary 5                      A4.
  Section 8, equation (8.1)        A6: the square of the length of what a question changes.
  Section 8, interference          A5: the bound on what asking changes.
  Section 8, noise                 A7: a noisy question here as an ideal one about here and elsewhere.
  Section 8, source of the
  chain law                        F1: a sequence here and the partners elsewhere; F2: the four probabilities;
                                   F3: the step to a state that an answer here asks for.
  Section 9                        G1: without the chain law; G2: without a question for every state, with the
                                   qubit beside a register, without (a), and two qubits side by side,
                                   without (b); G4: the three states of (2), over C and H.
  Proposition 19                   G5: the gain, (9.1), and its sign over R, C and H in dimension four; the step
                                   of the proof from one state to another; the two round trips over H that are
                                   given after the proof.
  Theorems 1 and 2(a),
  Proposition 18                   not checked: the script runs on finite samples and tests no proof.

The script uses exact arithmetic and needs only the Python 3 standard library. It runs for two to
three minutes. Run it from this folder:

  python3 -I -B kinematics_check.py
  python3 -I -B kinematics_check.py --mutate

With --mutate it also runs 22 altered versions of the claims it checks: the chain law for an
answer that can follow both answers, (3.1) for a state that does not exclude b, questions that never
make a difference, the bound on what asking changes without its factor 2, (8.1) with the probability of
the yes alone, projections that do not commute taken as questions without order, two noes over C whose
order never matters, Lemma 9 without its factor, Lemma 10 with one of the two changes alone, round
trips over H that can always be exchanged, the Born rule without the part along J, (B.2) without the
product of the coordinates, the wrong sign in Proposition 4(a), (7.1) with the no to Z added, the
partners elsewhere in the same order, the step to a state for a question that the state does not settle,
the chain law in the example without it, (a) for the qubit beside a register, (b) for the two qubits
side by side, two states kept apart by noes that begin with the no to t, (9.1) without its factor 2, and
a plan for the other arm that over H never does harm or never helps. Each must be detected; the
recorded run includes this.
