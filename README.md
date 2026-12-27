# The Number 42

**Spectral Bases, the (2,3,7) Triangle, and Hurwitz's Bound**

Walter A. Kehowski, PhD, Retd, and Claude (AI model, Anthropic)

The rings Z/42 and Z/84 have the same spectral basis, {21, 28, 36}, and they are the first two integers to share one.
This note shows that the basis is the (2,3,7) triangle written in integers: 21, 28 and 36 are 42(1 − 1/2), 42(1 − 1/3)
and 42(1 − 1/7), the terms behind Hurwitz's bound 84(g − 1). It explains why through Seifert fibered homology spheres, and
follows the pattern to its spherical twin, 30, and to the next pair, 47058 and 94116.

## Files

| File | Contents |
|---|---|
| `number42.pdf` | The paper |
| `number42.tex` | LaTeX source |
| `tessellation237.pdf` | Figure 1, needed to compile the paper |
| `tess.py` | Draws Figure 1 (needs NumPy and Matplotlib) |
| `verify42.py` | Checks the numerical claims (standard library only) |
| `abstract.txt` | Plain-text abstract for submission forms |

## Building

    latexmk -lualatex number42.tex

The paper uses LuaLaTeX with New Computer Modern in Book weight (packages `fontsetup` and `newcomputermodern`).

    python3 verify42.py          # isospectral search up to 100000
    python3 tess.py              # rewrites tessellation237.pdf

## AI disclaimer

AI (Claude, Anthropic) was used substantially in the mathematics, computations and writing. The paper has not been peer
reviewed. See its section "Contributions and use of AI".

## License

The paper is © 2026 Walter A. Kehowski and licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/); see `LICENSE`.

The scripts `verify42.py` and `tess.py` are licensed under the MIT License; see `LICENSE-CODE`.
