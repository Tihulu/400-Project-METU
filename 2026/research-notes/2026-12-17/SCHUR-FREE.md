# Schur-free searches · 17 December 2026

## Design before the production runs

We test whether a small singular value can be detected without first solving for a constrained state. The earlier coupled pilot used the answer to a classical linear system to prepare that state. Here we use two reflections and count the zero phase bin. No root, inverse, SVD, eigensolver or Schur solve is permitted in a sampled update. We use ideal classical simulation and retain the costs of long coherent filters. This is a different algorithm from VQE.

The three tests are (i) a two-field dCS recurrence, (ii) an adaptive radius controlled by finite counts against a fixed schedule at matched query cost, and (iii) two separate Kerr–Newman circuits, one for each of the angular and radial equations. Both complex quantities, frequency and separation constant, must be updated from counts in the last test.

Initial development inspected small-grid singular scales, classical roots and overlaps. Comparisons are exploratory. We use fresh seeds, separate references for scoring, and record failed runs. We will report logical operator calls, simulated shots and gate costs separately. The public website and main README remain untouched.
