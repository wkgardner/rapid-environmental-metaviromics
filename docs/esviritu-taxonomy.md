# EsViritu's species and genus labels are per-run, not per-accession

`Accession` is the only stable key for joining EsViritu results across runs. `species`, `genus` and
`subspecies` are derived columns that EsViritu may rewrite for the same accession from one run to
the next, so comparing two runs on a species name reports differences that are relabelings.

## The `adj_taxonomy` column

Every row of `<sample>.detected_virus.info.tsv` carries a boolean `adj_taxonomy`. `true` marks a row
whose taxonomy EsViritu adjusted during that run, using what else that run detected. The same
accession in a different run — different input reads, so a different set of co-detections — can come
back with the flag in the other state and a different name.

Roughly 6.7% of rows are flagged in a typical plate:

| run | rows | `adj_taxonomy = true` | distinct accessions |
|---|---|---|---|
| `rww_20261111_32824` (depletion) | 17,495 | 1,173 (6.70%) | 712 |
| 32843 (extraction, same 48 samples) | 16,836 | 1,117 (6.63%) | 679 |

The flag explains the label changes exactly. Of 16,073 `(sample, accession)` pairs present in both
runs, 23 carry a different `species`, and **all 23** had the flag flip (14 `false` → `true`,
9 `true` → `false`). The flag flipped on 76 pairs in total, so a flip does not always change the
name, but a changed name always came with one.

## Worked example: the same virus under two names

`LC133373.1` in sample `IA_Ottumwa_WPCF_20261014_S51`:

| run | `species` | `adj_taxonomy` | reads |
|---|---|---|---|
| 32824 | `s__Fur seal faeces associated circular DNA virus` | `false` | 42 |
| 32843 | `s__Porcine circovirus 5` | `true` | 43 |

One accession, 42 against 43 reads, two names. Joined on `species` this reads as one virus lost and
a porcine circovirus gained. Joined on `Accession` it is one detection, unchanged.

The two names also carry very different weight to a human reader — a named porcine pathogen against
an environmental circular DNA virus — so the relabeling changes how the row reads while the
underlying evidence stays put. Check `adj_taxonomy` before treating a new species name as a new
detection.

## Joining across runs

1. Join on `Accession`. Treat `species`, `genus` and `subspecies` as attributes of the row, not keys.
2. Compare names only after the join, as a diff of labels on a matched accession.
3. Carry `adj_taxonomy` into any comparison table. A label difference where either side is flagged
   is a relabeling, not a detection difference.
4. Aggregate to genus by accession first, then look up the genus, so a per-run genus rewrite cannot
   move reads between groups.

Scale check before attributing anything to this: on 32824 against 32843 it accounts for 2 of 40
depletion-only species and 2 of 7 extraction-only species. It is small in aggregate and decisive on
individual calls, which is the opposite of what a count of affected rows suggests.

## Reproduce

```python
import polars as pl
from pathlib import Path

def load(results_directory: Path) -> pl.DataFrame:
    """Every detection in one run's esviritu_results, keyed by sample and accession."""
    return pl.concat(
        [
            pl.read_csv(table, separator="\t", infer_schema_length=20000).select(
                sample_id=pl.lit(table.parent.name),
                reference=pl.col("Accession"),
                species=pl.col("species"),
                adj=pl.col("adj_taxonomy"),
                read_count=pl.col("read_count"),
            )
            for table in sorted(results_directory.glob("*/*.detected_virus.info.tsv"))
        ],
        how="vertical_relaxed",
    )

shared = load(first_run).join(load(second_run), on=["sample_id", "reference"],
                              how="inner", suffix="_other")
relabeled = shared.filter(pl.col("species") != pl.col("species_other"))
```

`esviritu_results` sits under `<outdir>/03_genome_mapping_based_calling/esviritu_results/`.
