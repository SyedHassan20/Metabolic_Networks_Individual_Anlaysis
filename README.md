# Reciprocal connections change which metabolic reactions qualify as hubs

The published supplementary workbook in `data/` contains the five reaction adjacency matrices. The scripts use paths relative to their own location.

Install the dependencies and run the analysis and plotting scripts:

```sh
python -m pip install -r requirements.txt
python run_analysis.py
python make_figure.py
```

`run_analysis.py` checks the published graphs, selects hubs under both counting rules, and runs 10,000 permutations per organism. It writes the hub lists, overlaps, and p-values to CSVs in `data/`. 

The saved CSVs also let you run `make_figure.py` on its own. That script saves the figure as a PNG.
