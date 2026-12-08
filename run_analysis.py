"""Reproduce the hub-overlap and permutation results from the published workbook."""

from pathlib import Path
import numpy as np
import pandas as pd

# I keep the model order and Python workflow from the starting notebook.
project_dir = Path(__file__).resolve().parent
workbook = project_dir / "data" / "12859_2019_2897_MOESM2_ESM.xlsx"
output_dir = project_dir / "data"
output_dir.mkdir(exist_ok=True)
models = ["iJO1366", "iYO844", "iAF987", "iYL1228", "iMM904"]
organisms = ["E. coli", "B. subtilis", "G. metallireducens", "K. pneumoniae", "S. cerevisiae"]
published_counts = [(1251, 9099), (748, 6489), (900, 8049), (1137, 8084), (881, 10460)]
hub_fraction = 0.05
permutation_count = 10_000
random_seed = 206
test_models = models.copy()


def read_graph(book, sheet, expected_counts):
    """Load a published graph and check its labels and adjacency values.

    Args:
        book: Open pandas ExcelFile.
        sheet: Worksheet name.
        expected_counts: Published pair of node count and directed arc count.

    Returns:
        Boolean adjacency array and reaction IDs in matching matrix order.

    Raises:
        ValueError: If graph format or published counts do not match.
    """
    # Matching IDs prevent us from assigning degrees to the wrong reactions.
    frame = pd.read_excel(book, sheet_name=sheet, index_col=0)
    ids = frame.index.astype(str).str.strip()
    columns = frame.columns.astype(str).str.strip()
    if not ids.is_unique or not ids.equals(columns):
        raise ValueError("Reaction IDs must be unique and aligned")
    values = frame.to_numpy()
    if not np.isin(values, [0, 1]).all() or np.any(np.diag(values)):
        raise ValueError("Expected binary values and no self-links")
    if (len(values), int(values.sum())) != expected_counts:
        raise ValueError("Counts do not match the paper")
    return values.astype(bool), ids


# The E. coli worksheet uses a slightly different spelling of the model ID.
graphs = {}
reaction_ids = {}
with pd.ExcelFile(workbook, engine="openpyxl") as book:
    for model, counts in zip(models, published_counts):
        search = "coli" if model == "iJO1366" else model
        sheet = next(name for name in book.sheet_names if search in name)
        graphs[model], reaction_ids[model] = read_graph(book, sheet, counts)

# The paper's AACPS1 example checks the incoming/outgoing convention.
position = reaction_ids["iJO1366"].get_loc("AACPS1")
assert graphs["iJO1366"][:, position].sum() == 57
assert graphs["iJO1366"][position].sum() == 7
print("All five graph counts and the AACPS1 check passed.")


def select_hubs(degrees, fraction=0.05):
    """Select the highest degrees, including all ties at the cutoff.

    Args:
        degrees: One numerical degree per reaction.
        fraction: Fraction selected before adding cutoff ties.

    Returns:
        Hub membership mask and numerical degree cutoff.

    Raises:
        ValueError: If degrees are empty or fraction is outside (0, 1].
    """
    values = np.asarray(degrees)
    if values.size == 0 or not 0 < fraction <= 1:
        raise ValueError("Provide degrees and a valid hub fraction")
    target_count = int(np.ceil(len(values) * fraction))
    cutoff = np.sort(values)[-target_count]
    return values >= cutoff, int(cutoff)


def hub_overlap(total_hubs, distinct_hubs):
    """Return the fraction of total-degree hubs also selected by distinct degree."""
    return np.count_nonzero(total_hubs & distinct_hubs) / np.count_nonzero(total_hubs)


# I check the degree identity with the three-node example before using real graphs.
toy = np.array([[0, 1, 0], [1, 0, 1], [0, 0, 0]], dtype=bool)
assert (toy.sum(axis=0) + toy.sum(axis=1))[1] == 3
assert (toy | toy.T).sum(axis=1)[1] == 2

# I calculate every reaction's scores and preserve its identity in the result table.
degree_tables = {}
hub_masks = {}
records = []
for model, organism in zip(models, organisms):
    matrix = graphs[model]
    incoming = matrix.sum(axis=0)
    outgoing = matrix.sum(axis=1)
    total = incoming + outgoing
    distinct = (matrix | matrix.T).sum(axis=1)
    reciprocal = (matrix & matrix.T).sum(axis=1)
    assert np.array_equal(total, distinct + reciprocal)

    total_hubs, total_cutoff = select_hubs(total, hub_fraction)
    distinct_hubs, distinct_cutoff = select_hubs(distinct, hub_fraction)
    hub_masks[model] = (total_hubs, distinct_hubs)
    degree_tables[model] = pd.DataFrame({
        "In degree": incoming, "Out degree": outgoing,
        "Total degree": total, "Distinct neighbors": distinct,
        "Reciprocal neighbors": reciprocal,
        "Total hub": total_hubs, "Distinct hub": distinct_hubs,
    }, index=reaction_ids[model])
    degree_tables[model].index.name = "Reaction"
    records.append({
        "Model": model, "Organism": organism, "Reactions": len(matrix),
        "Total cutoff": total_cutoff, "Distinct cutoff": distinct_cutoff,
        "Total hubs": int(total_hubs.sum()), "Distinct hubs": int(distinct_hubs.sum()),
        "Shared hubs": int((total_hubs & distinct_hubs).sum()),
        "Overlap": hub_overlap(total_hubs, distinct_hubs),
    })
observed = pd.DataFrame(records).set_index("Model")


def shuffle_reciprocity(matrix, distinct_hubs, repetitions, seed, fraction=0.05):
    """Randomly relocate reciprocity among fixed connected reaction pairs.

    Args:
        matrix: Binary adjacency array with zero diagonal.
        distinct_hubs: Fixed membership based on distinct-neighbor degree.
        repetitions: Number of random assignments.
        seed: Seed for reproducible random sampling.
        fraction: Hub fraction before adding cutoff ties.

    Returns:
        Arrays of shuffled overlap fractions and total-degree hub-list sizes.
    """
    # The upper triangle counts each unordered connected pair once.
    connected = matrix | matrix.T
    left, right = np.where(np.triu(connected, k=1))
    reciprocal_count = int(np.triu(matrix & matrix.T, k=1).sum())
    distinct = connected.sum(axis=1)
    assert distinct.sum() == 2 * len(left)
    assert matrix.sum() == len(left) + reciprocal_count

    rng = np.random.default_rng(seed)
    overlaps = np.empty(repetitions)
    hub_counts = np.empty(repetitions, dtype=int)
    for iteration in range(repetitions):
        selected = rng.choice(len(left), size=reciprocal_count, replace=False)
        endpoints = np.concatenate([left[selected], right[selected]])
        reciprocal = np.bincount(endpoints, minlength=len(matrix))
        total = distinct + reciprocal
        # These checks ensure every shuffle preserves the stated null constraints.
        assert reciprocal.sum() == 2 * reciprocal_count
        assert total.sum() == 2 * matrix.sum()
        total_hubs, cutoff = select_hubs(total, fraction)
        overlaps[iteration] = hub_overlap(total_hubs, distinct_hubs)
        hub_counts[iteration] = total_hubs.sum()
    return overlaps, hub_counts


# This toy graph has two possible reciprocal assignments; both preserve the hub.
toy_hubs, _ = select_hubs((toy | toy.T).sum(axis=1))
toy_overlaps, _ = shuffle_reciprocity(toy, toy_hubs, 100, random_seed)
assert np.all(toy_overlaps == 1)

# I keep the lower-overlap alternative fixed for all five organisms.
null_overlaps = {}
records = []
for index, model in enumerate(test_models):
    shuffled, hub_counts = shuffle_reciprocity(
        graphs[model], hub_masks[model][1], permutation_count,
        random_seed + index, hub_fraction
    )
    null_overlaps[model] = shuffled
    overlap = observed.loc[model, "Overlap"]
    extreme = int(np.count_nonzero(shuffled <= overlap))
    p_value = (extreme + 1) / (permutation_count + 1)
    records.append({
        "Model": model, "Observed overlap": overlap,
        "Mean null overlap": shuffled.mean(),
        "Null 2.5%": np.quantile(shuffled, 0.025),
        "Null 97.5%": np.quantile(shuffled, 0.975),
        "Observed minus null mean": overlap - shuffled.mean(),
        "Shuffles at or below observed": extreme,
        "Permutations": permutation_count, "One-sided p": p_value,
        "Bonferroni p (five tests)": min(1, len(test_models) * p_value),
        "Smallest shuffled hub list": hub_counts.min(),
        "Largest shuffled hub list": hub_counts.max(),
    })
tests = pd.DataFrame(records).set_index("Model")


# I save the data behind every panel.
observed.to_csv(output_dir / "observed_hub_overlap.csv")
tests.to_csv(output_dir / "permutation_test_summary.csv")
for model in models:
    degree_tables[model].to_csv(output_dir / f"{model}_reaction_degrees_and_hubs.csv")
pd.DataFrame(null_overlaps).to_csv(output_dir / "permuted_overlaps.csv", index=False)
print("Saved analysis CSVs to:", output_dir)
