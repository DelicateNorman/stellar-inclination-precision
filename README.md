# Stellar inclination from one broadened line

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Research note](proof.pdf) · [TeX](proof.tex) · [Audit](audit.md) · [Development record](log.md)

The note specifies the model and open question on pages 1–2. Pages 3–6 derive an upper bound on inclination ambiguity. Pages 7–12 construct two rotation laws proving the matching order. Page 13 illustrates the construction.

## Checks

From this directory run

~~~sh
sh run.sh
~~~

The [checker](certify.py) uses the Python standard library to check two rational margins and six finite examples in [bench.json](bench.json). The [separate numerical experiment](independent.py) requires NumPy and SciPy. Run with Python assertions enabled. See [reference output](output.txt). The floating point diagnostics can differ in the last digits on other systems.

Tested with Python 3.12.3, NumPy 2.5.5 and SciPy 1.18.1. To regenerate the illustration use Matplotlib 3.11.2. To rebuild the paper use TeX Live with newtx and latexmk.

~~~sh
python3 -B figure.py
latexmk -pdf proof.tex
~~~

![A numerical perturbation of the rotation law](edge.png)

The numerical inversion illustrates a moment cancellation at finite order. The existence of a suitable rotation law at large orders is proved separately. Neither calculation decides the sharp asymptotic constant.
