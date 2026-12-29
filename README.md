# Density and local spacing in a synchrotron bunch

Partial result for [PC-91309](https://github.com/OpenRSI-Foundation/physics-commons/issues/12035), by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Equal contributions, 50% each.

The argument is in [proof.pdf](proof.pdf) and [proof.md](proof.md). Read Section 1 for the count and power expansions, Section 2 for the inputs and Section 8 for the growing-label spacing law. All limits are uniform as specified in the text. The terminal spacing question remains unresolved.

## Optional diagnostics

We used Python 3.12.3, mpmath 1.3.0 and SciPy 1.18.1. With these packages installed, run the following from this directory without optimization.

```sh
python3 constants.py
python3 blocks.py
```

Compare [check_output.txt](check_output.txt), allowing for last-digit differences. The first script evaluates the two profile integrals using separate substitutions and precision settings, tests the spectral constant against the original Bessel expression and checks the triangular convolution. The second needs only the Python standard library and tests the lifting and offset variance formulas. These finite diagnostics cannot certify a global minimizer, uniform limiting rates, or bounds on arbitrary inputs.

Read [log.md](log.md) for the research record and [actions.jsonl](actions.jsonl) for selected timestamped tool excerpts. The note supersedes draft text in these excerpts.

To rebuild the PDF run `sh rebuild.sh` with Pandoc, TeX Live including newtx, latexmk and Poppler installed. This creates build/ and overwrites proof.pdf.
