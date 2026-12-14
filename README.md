# PC-90040 — negative counterexample

Read `settlement.md` for the switch, proof and error budget. `convergence.md`
derives the radial identities used there and includes a separate general
convergence theorem. The proof is self-contained apart from standard
mathematical identities and the use of Arb ball arithmetic.

Reproduction (tested with CPython 3.13.13 and python-flint 0.9.0):

```sh
python -m pip install python-flint==0.9.0
python certify.py
python certify.py --fine
```

Keep Python assertions enabled. The first run suffices; the second uses
different spacing and precision. `result.log` and `fine.log` record both
runs, with columns for mode, Arb enclosure of its quadrature and elapsed
seconds. Only the last line includes the angular multiplicities. The ball
radii in the logs are **not** discretization or angular-tail bounds; those
are proved in the text. No network or external data is used by the verifier.
