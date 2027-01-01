# A caloric-restriction benchmark for body weight and lifespan in mouse intervention studies

Analysis data, source tables and figures for the manuscript by Paul-Edouard Bouvet.

```sh
python -m pip install -r requirements.txt
python -B code/validate_repository.py --render
```

The command recomputes the source tables, checks the deposited workbook, calculator and release manifest, and renders Figs. 1–5 and Appendix Fig. S1.1 in a temporary directory. To retain the fresh outputs, run:

```sh
python -B code/export_results.py data/benchmark.xlsx --output-dir ../reproduced/results
python -B code/reproduce_manuscript_figures.py data/benchmark.xlsx --output-dir ../reproduced/figures --dpi 600
```

The deposited PNGs are the manuscript and appendix images. Font and graphics-library versions can affect fresh raster output. The reference render used Arial and Matplotlib 3.10.5, and regeneration was checked with Arial and Matplotlib 3.11.0.

- [Data](data/DATA_DICTIONARY.md)
- [Source tables](results/README.md)
- [Search and appraisal records](methods/README.md)
- [Citation](CITATION.cff) and [licences](LICENSE)

[Open the live calculator](https://quantcell.github.io/weight-adjusted-lifespan-benchmark/residual_calculator.html).
