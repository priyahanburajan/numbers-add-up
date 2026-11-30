# Do the numbers add up?

**A free, private consistency checker for the statistics in papers, theses and reports.**

Paste a paragraph and every reported **t, F, χ², r and z** test is recomputed and marked like a proof: green if the reported p-value fits, red if it cannot be right, with a note when the error flips the conclusion. Five more checks catch other impossible numbers.

**Try it:** https://priyahanburajan.github.io/numbers-add-up/

## What it checks

| Check | What it catches | Method |
|---|---|---|
| Test statistics in text | p-values that don't match their t, F, χ², r or z statistic and degrees of freedom | Exact distributions, allowing for rounding (as in statcheck, Nuijten et al., 2016) |
| Is this average possible? | Means that no set of whole-number answers could produce | GRIM test (Brown & Heathers, 2017) |
| Do the percentages fit? | Percentages impossible for the stated n; the smallest n consistent with all of them | Exact counts |
| Is this spread possible? | SDs larger than bounded data (e.g. a 1–5 scale) can have | Maximum-variance bound |
| Does the interval match the p? | 95% CIs (ratios or differences) that disagree with the reported p | Altman & Bland (BMJ, 2011) |
| Does the total add up? | Parts that don't sum to the reported total, allowing only for real rounding | Exact arithmetic |

## Private by design

Everything runs in your browser. Nothing you paste is uploaded anywhere, so it is safe for unpublished manuscripts and confidential reports. It needs no server, sign-up or API key.

## A red mark is a question, not an accusation

Typos, one-tailed tests, corrections such as Greenhouse–Geisser, or unusual rounding can explain a mismatch. Check the original before drawing conclusions.

## Files

- `index.html`: the complete app (one file, works offline once loaded)
- `engine.js`: the statistics engine as a standalone module
- `test-engine.js`: checks of the engine against textbook values (`node test-engine.js`)

## Author

Dr. Priyah Anburajan, Ph.D. (Mathematics), [ORCID 0000-0002-2797-5321](https://orcid.org/0000-0002-2797-5321). Licensed under the MIT License.
