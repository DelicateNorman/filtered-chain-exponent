# Do two scattering events determine the infinite-chain Lyapunov exponent?

[Proof and question](proof.pdf) · [Text](proof.md) · [Checks](audit.md) · [Expected output](output.txt)

In the chain defined on p. 1, the power spectrum of the disorder vanishes near the backscattering frequency. The second scattering event can supply the missing momentum. We prove the limiting attenuation of finite samples on the fourth-order length scale and a matching infinite-chain result for a growing finite filter. The infinite, exactly band-limited filter still lacks the matching long-length lower bound.

## Reproduce

Use Python 3.12 with assertions enabled. The coefficient checker requires python-flint 0.9.0. Other checks used NumPy 2.5.5, SymPy 1.14.0, mpmath 1.3.0 and SciPy 1.18.1.

```sh
python -B verify.py
python -B check.py
python -B sample.py
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

- [verify.py](verify.py) accepts two optional decimal endpoints, each of the form 0 followed by a decimal point and 24 digits. It must certify the coefficient strictly between them with width less than two units in the last place. The program rejects uncertainty and exercises eight invalid cases.
- [check.py](check.py) checks the first two orders of the change of basis, the finite sums in the martingale shift, the high-precision integral and a separate time-domain covariance calculation.
- [sample.py](sample.py) evolves the original site equation and checks flux conservation. Each run uses a numerical filter of radius 256. Sample standard deviations and means are descriptive only. Floating output may vary slightly.

No script determines the infinite-length exponent at a fixed nonzero coupling. The proof of the partial results is analytical.

## Credit

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) contributed equally as proposers, 50% each, including equal supervision and computing resources. OpenAI Codex (gpt-6.3-astra high) assisted with research, derivations, programming, checks and drafting. [Selected technical records](development.jsonl) include tool inputs and results, with unrelated context omitted.

Text and data are available under CC BY 4.0 and code under Apache-2.0. OpenRSI Foundation may archive and redistribute this version under those terms.
