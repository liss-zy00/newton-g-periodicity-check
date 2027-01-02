# Newton's G periodicity check

**A well-known 2015 analysis says "constant G plus extra noise" beats a 5.9-year wave in the measurements of G by a factor of about e³⁰. That number comes from a prior left out of the code. With the prior included, the two models are tied. The wave is still not needed, but the data of the time did not reject it. The author of the 2015 analysis has [confirmed the error](https://github.com/mattpitkin/periodicG/issues/1) and [merged the correction](https://github.com/mattpitkin/periodicG/pull/2) into the notebook.**

Laboratories disagree on the gravitational constant G by far more than their error bars. In 2015, [Anderson et al.](https://arxiv.org/abs/1504.06604) proposed that the values follow a wave of 5.9 years. [Pitkin](https://arxiv.org/abs/1505.06725) answered with a Bayesian comparison of four models and a [public notebook](https://github.com/mattpitkin/periodicG), which made this check possible. Anderson et al. [replied](https://arxiv.org/abs/1508.00532) that they could not reproduce his result and suspected an error, without saying where.

## Findings

**1. The prior on the mean value of G is missing from the two models with a wave.** The term is `logpriormuG`. The 2015 notebook adds it in cells 8, 11, 31 and 33 (no wave) and leaves it out in cells 14, 17, 35 and 37 (wave), counting from 0. The notebook's own formulas for those two models include it.

The term is worth +30.8 in ln Z. Leaving it out lowers both wave models by that amount.

| ln odds | Data of Anderson et al.: published | corrected | Data of Schlamminger et al.: published | corrected |
|---|---|---|---|---|
| noise vs wave + noise (H2/H4) | 29.9 | **−0.9** | 29.9 | **−0.9** |
| noise vs wave alone (H2/H3) | 30.3 | **−0.6** | 74.4 | **43.6** |

Values between −1 and 1 are a tie. This code reproduces all 16 values of ln Z printed in the notebook to two decimals when the term is left out. Finer grids give −0.8, −0.8, 0.0 and 40.6 for the corrected values.

**2. A simple proof that something is missing.** Odds cannot depend on units. In the notebook they do: writing G in units of 10⁻¹¹ instead of SI would change the published 29.9 to 4.6.

**3. What stands and what falls.**

| Statement in the 2015 comment | With the prior included |
|---|---|
| The quoted errors alone are not enough | stands, by more than e¹³⁰ |
| The wave is not needed | stands: adding it does not improve the evidence |
| With corrected dates, a wave without extra noise fails | stands, by about e⁴⁰ |
| Noise is favoured over the wave by e³⁰ or more | falls: it is a tie |

**4. Later measurements do not follow the wave as published.** The HUST group measured G from 2014 to 2018 ([Li et al. 2018](https://doi.org/10.1038/s41586-018-0431-5)). For any date in 2016, the curve of Anderson et al. is at least 250 parts per million (ppm) below the value measured that year, and the version with corrected dates at least 180 ppm. The measurement error is 14 ppm.

## Find what you need

| You want | Go to |
|---|---|
| ln Z of the four models: notebook, without the term, with the term | [`results/evidence.csv`](results/evidence.csv) |
| The 2015 curves against the seven HUST campaigns | [`results/wave_vs_hust.csv`](results/wave_vs_hust.csv) |

## Reproduce

```bash
python code/evidence.py          # about 1 minute
python code/evidence.py fine 0   # finer grids, data set 0 or 1
python code/wave_vs_hust.py
```

Python 3 and numpy. The data are inside the scripts.

## Earlier work

- Gunapati et al. ([arXiv:1803.06473](https://arxiv.org/abs/1803.06473)) computed the same evidences in 2018 with other software and also found similar values for H2 and H4. They did not comment on the difference from e³⁰.
- Desai ([arXiv:1607.03845](https://arxiv.org/abs/1607.03845)) found no need for a wave with other statistical methods. This check does not affect that work.
- No earlier correction of the 2015 comment was found on arXiv, on the web or in the notebook's repository. After our report, the author merged our fix into the notebook on 2 January 2027 and said they will consider correcting the arXiv version.

## Limits

- Independent work, not peer reviewed. The author of the notebook confirmed on 31 December 2026 that the term is missing and that the corrected numbers look right ([issue 1](https://github.com/mattpitkin/periodicG/issues/1)). Finding 4 and the finer grids were not part of that exchange.
- The notebook sets a wide range for the period. A narrow range around 5.9 years, chosen in advance, would favour the wave more.
- For the second data set, the notebook keeps prior ranges taken from the first one. This was kept.
- HUST publishes only the year of each campaign. If its apparatus had an unknown fixed offset, the smaller wave with corrected dates could still fit the data for well-chosen dates.
- None of this explains why the laboratories disagree.

## Cite and reuse

See [`CITATION.cff`](CITATION.cff). Please also cite Pitkin 2015, EPL 111, 30002; Anderson et al. 2015, EPL 110, 10002; and Schlamminger, Gundlach & Newman 2015, PRD 91, 121101(R). Code under the [MIT licence](LICENSE).
