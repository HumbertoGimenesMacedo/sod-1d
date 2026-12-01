# Scripts

Scripts that produce the figures of the documentation.

| Script | Output |
|---|---|
| `readme_figure.py` | figure and animation of the README (`docs/figures/sod_exact_*`) |
| `exact_riemann.py` | exact Riemann solver used by the scripts (Toro, chapter 4) |

## Requirements

- Python 3.11 or later with numpy, matplotlib and pillow;
- a LaTeX installation with the cm-super fonts and dvipng (the text of the
  figures is typeset by LaTeX).

## Usage

From the root of the repository:

```sh
python scripts/readme_figure.py                     # figures and animations
python scripts/readme_figure.py --static-only       # figures only
python scripts/readme_figure.py --output other/dir  # another folder
```

The exact solver reproduces the star-region values of Toro's Table 4.3 and
agrees with the independent `sodshock` package to round-off.
