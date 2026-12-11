# ihnibs-bench

C implementation and benchmarks of
- BBS-NIBS (Section 3 of the IH-NIBS paper) and IH-NIBS (Section 5)
- PS-NIBS: the NIBS of Baldimtsi, Hanzlik and Yadav (ePrint 2026/400, Construction 1, Figure 4), for comparison

on BLS12-381. Pairings and curve arithmetic come from the MCL library (v4.46).

## Build

macOS: `xcode-select --install` (once). Linux: `sudo apt install build-essential git`.

    make            # first run downloads MCL v4.46 to ~/mcl and builds it (1-3 min)
    ./tests
    ./bench 100 2   # 100 iterations per measurement, 2 s pause between rows (MacBook Air has no fan)

To put MCL somewhere else: `make MCL_DIR=/path/to/mcl`.

## Graphs

    python3 -m venv .venv                   # once
    .venv/bin/pip install matplotlib        # once
    make plot                               # runs ./bench 100 2 > results.txt, then plot.py

Homebrew's Python does not allow `pip install` outside a virtual environment, hence `.venv`.
To redraw the graphs from an existing results.txt without rerunning the benchmark: `.venv/bin/python3 plot.py results.txt`.

This writes four graphs, each as PDF and PNG:
- `fig_single_issuer`: times, BBS-NIBS vs PS-NIBS
- `fig_single_issuer_sizes`: key and signature sizes, BBS-NIBS vs PS-NIBS
- `fig_ihnibs`: IH-NIBS times vs n
- `fig_ihnibs_sizes`: IH-NIBS sizes vs n (issuer pk and sk do not depend on n, so they are not plotted)
Use `make plot ITERS=200 PAUSE=5` to change the settings. The values of n are set at the top of `src/bench.c`.

## Notes

- Times are medians in ms, single thread.
- Obtain excludes the pre-signature check (eq. 3 / eq. 9); PS-NIBS has no such check.
- PS-NIBS: the proof in Section 4.2 of ePrint 2026/400 is implemented with three changes: +c instead of -c in verification, m added to the challenge hash, and a check that psi1 != 1. `tests.c` shows what goes wrong without each one.
- Random scalars are 64 bytes from `getentropy` reduced mod p. `mclBnFr_setByCSPRNG` is not used because it is not uniform.