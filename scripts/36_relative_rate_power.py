"""Power of the relative-rate tests with gar as outgroup (Table S8k). Run after 31.
Given the number n of changes unique to either copy, the faster copy receives each change with probability r / (1 + r) when it
evolves r times as fast. Power is the exact binomial probability that the chi-square test (1 d.f.) gives P < 0.05, before
correction for multiple testing. Output: out/matched/relative_rate_power.tsv"""
import numpy as np, pandas as pd
from scipy.optimize import brentq
from scipy.stats import binom, chi2
O = 'out/matched'; CRIT = chi2.isf(.05, 1)
def power(n, r):
    k = np.arange(n + 1); return binom.pmf(k, n, r / (1 + r))[(2 * k - n) ** 2 / n > CRIT].sum()
def smallest(n, target=.8):
    """Rate ratio at which power reaches the target, solved exactly and then rounded to one decimal."""
    return round(brentq(lambda r: power(n, r) - target, 1, 100), 1)
def wilson(k, n, z=1.959964):
    p, d = k / n, 1 + z * z / n; m, h = (p + z * z / (2 * n)) / d, z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / d; return m - h, m + h
R = pd.read_csv(f'{O}/relative_rate.tsv', sep='\t'); R = R[R.outgroup == 'gar']; rows = []
for r in R.itertuples():
    a, b = r.unique_to_a, r.unique_to_b; n = a + b; lo, hi = wilson(max(a, b), n)
    rows.append([r.pair, r.species, a, b, r.p, round(max(a, b) / n, 2), round(lo, 2), round(hi, 2), smallest(n)] + [round(power(n, x), 2) for x in (1.5, 2, 3)])
T = pd.DataFrame(rows, columns=['pair', 'species', 'unique_to_a', 'unique_to_b', 'p', 'share_on_faster_copy', 'ci_low', 'ci_high', 'smallest_ratio_80pct_power', 'power_ratio_1.5', 'power_ratio_2', 'power_ratio_3'])
T.to_csv(f'{O}/relative_rate_power.tsv', sep='\t', index=False); print(T.to_string(index=False))