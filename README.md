# titration-analysis

Finding the end point and pKa from potentiometric titration data (pH vs volume), with four methods compared on the same dataset.

In the electrochemical analysis part of my analytical chemistry course at IIT Delhi, we locate end points by drawing first- and second-derivative plots by hand and then reading pKa off the half-equivalence point. I wanted to see how much the method matters. I also wanted to try the Gran plot and a full least-squares fit, which we discussed but never carried out.

![analysis](figures/analysis.png)

## What it does

`titration.py` contains:

- **Forward model.** `ph_weak_acid()` gives the pH for a monoprotic acid titrated with NaOH by solving the full charge balance

  [H⁺] + [Na⁺] = [OH⁻] + [A⁻]

  numerically at each volume. Unlike the usual "four regions" approximations it is valid everywhere, including the start and the end point. Setting Ka very large gives the strong acid–strong base curve.
- **First derivative.** The peak of dpH/dV, refined with a parabola through the three highest points.
- **Second derivative.** Where d²pH/dV² crosses zero, found by linear interpolation.
- **Gran plot.** Rearranging Henderson–Hasselbalch gives Vb·10⁻ᵖᴴ = Ka(Ve − Vb), so plotting the left side against Vb gives a straight line. The x-intercept is Ve and the slope is −Ka. It uses only data before the end point, which is its practical advantage.
- **Full curve fit.** `scipy.optimize.curve_fit` adjusts the acid concentration and pKa so the forward model matches every point.

## Test on data with known answers

To know which method is right, I generated a titration where the true values are known: 25.00 mL of 0.0984 M acetic acid, 0.1000 M NaOH, pKa 4.76, so the true Ve is **24.60 mL**. Volumes follow how we sample in lab: 1 mL steps, then 0.1 mL near the jump. Gaussian noise of 0.02 pH units (meter) and 0.01 mL (burette reading) is added (`make_test_data.py`).

```
$ python analyse.py data/acetic_acid_simulated.csv --Va 25 --Cb 0.1

method                   Ve / mL     pKa
1st derivative            24.586
2nd derivative            24.586
Gran plot                 24.912    4.77
half-equivalence                    4.75
full curve fit            24.600    4.75
```

What I took from this:

- The derivative methods are within 0.02 mL of the truth, which is about the resolution of the 0.1 mL steps. The second derivative is noisy, so it only works when there are closely spaced points around the jump.
- The Gran plot is off by 0.3 mL (about 1.3%). Vb·10⁻ᵖᴴ amplifies pH error, since 0.02 pH units is about 5% in [H⁺], and the plot has to extrapolate. On noise-free data it gets 25.00 ± 0.1 mL (see tests), so the problem is noise rather than the method. In a real experiment it is still useful when the region around the end point is poorly defined.
- Fitting the whole curve uses every point and gives the most accurate answer. The quoted ± is only the statistical error from the fit. Real errors from burette and electrode calibration would be larger.

## Running it

```
pip install numpy scipy matplotlib pytest
python make_test_data.py
python analyse.py data/acetic_acid_simulated.csv --Va 25 --Cb 0.1
pytest tests
```

To analyse your own data, use a CSV with a header line and two columns, volume (mL) and pH, and pass the analyte volume and titrant concentration.

The tests check textbook values: 0.1 M HCl starts at pH 1.00 and is pH 7.00 at equivalence, 0.1 M acetic acid starts at pH 2.88, and pH = pKa at half-equivalence. They also check that every method recovers known Ve and pKa.

## Limitations / next steps

- Concentrations are used in place of activities. At ionic strength around 0.05 M this shifts the apparent pKa by roughly 0.1. A Davies-equation correction would be a natural next step.
- Monoprotic acids only. Polyprotic acids (H₃PO₄, amino acids) need more terms in the charge balance and would show multiple end points.
- I'd like to run this on my own lab readings next semester and compare with the end point from the indicator.
