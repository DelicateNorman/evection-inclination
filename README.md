# Inclination windows near relativistic evection

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Research note](proof.pdf) · [TeX](proof.tex) · [Audit](audit.md) · [Development record](log.md)

Page 1 gives the monotonicity question. Pages 2–4 derive the oscillator and its limiting trace. Pages 5–7 give bounds at large and small strength. Page 8 explains a certified point at unit strength. Page 9 compares the limiting and finite-gap traces and discusses prior work.

From this directory run

~~~sh
sh run.sh
~~~

The [Taylor checker](certify.py) computes enclosures independently of the [requested intervals](bench.json), compares them, and tests nine incorrect intervals. It uses python-flint. The [finite-gap comparison](independent.py) integrates both branches in a different coordinate with NumPy and SciPy. Compare to [sample output](output.txt). Numerical diagnostics can differ slightly across machines.

Use Python with assertions enabled. Tested with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5 and SciPy 1.18.1. Rebuilding the plot requires Matplotlib (tested with 3.11.2). The PDF uses TeX Live with newtx.

~~~sh
python3 -B figure.py
latexmk -pdf proof.tex
~~~

![Half-turn trace and the fraction of unstable energy gaps on a log scale](windows.png)
