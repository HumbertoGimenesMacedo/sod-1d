# sod1d_post

Post-processing of the results of [sod1d](https://github.com/HumbertoGimenesMacedo/sod-1d):
reading of the solutions and of the metadata of the runs, metrics of the
solutions (positions and widths of the discontinuities, overshoots, entropy
errors, wall heating), figures for papers and reports, and LaTeX tables.

```sh
pip install -e python            # from the root of the repository
python -m sod1d_post regenerate  # every figure and table of docs/verification
```

The documentation is in [`docs/post-processing.md`](../docs/post-processing.md).
