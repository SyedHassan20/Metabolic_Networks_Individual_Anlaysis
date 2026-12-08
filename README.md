# Reproduce the BMI 206 report

The published supplementary workbook in `data/` contains the five reaction adjacency matrices. The scripts use paths relative to their own location.

From this folder, install the dependencies and run the analysis and plotting scripts:

```sh
python -m pip install -r requirements.txt
python run_analysis.py
python make_figure.py
```

`run_analysis.py` checks the published graphs, selects hubs under both counting rules, and runs 10,000 permutations per organism. It writes the hub lists, overlaps, and p-values to CSVs in `data/`. The saved CSVs also let you run `make_figure.py` on its own. That script saves Figure 1 as PNG and PDF next to the code.

`report.txt` contains the local report draft. The scripts reproduce the numerical results and figure. The draft provides the written interpretation and caption.
