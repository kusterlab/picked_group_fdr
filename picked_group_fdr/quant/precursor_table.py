"""Adds precursor quantifications from an in-memory precursor table (pandas
DataFrame) to protein groups, as an alternative to parsing an evidence file.

Each intensity column of each experiment is treated as a separate LFQ
experiment, e.g. TMT channels across TMT batches, to activate MaxLFQ (pairwise
median ratios) across all channels.
"""

from __future__ import annotations

import logging
from typing import List

import numpy as np
import pandas as pd

from .. import digest
from .. import helpers
from ..precursor_quant import PrecursorQuant

# for type hints only
from .. import results
from .. import protein_groups as pg

logger = logging.getLogger(__name__)

REQUIRED_COLUMNS = ["Modified sequence", "Charge", "Fraction", "PEP", "id"]


def add_precursor_quants(
    precursors: pd.DataFrame,
    intensity_columns: List[str],
    experiment_column: str,
    protein_groups: pg.ProteinGroups,
    protein_group_results: results.ProteinGroupResults,
    peptide_to_protein_map: digest.PeptideToProteinMap,
) -> results.ProteinGroupResults:
    """Assigns precursors that uniquely map to a single protein group.

    Precursors are stored lazily per protein group: PrecursorQuant objects are
    only created when iterating, which avoids holding one object per precursor
    and intensity column in memory.

    Args:
        precursors: precursor table with the columns in REQUIRED_COLUMNS,
            experiment_column and intensity_columns. "Modified sequence" is in
            MaxQuant format with flanking underscores, e.g. _PEPM(ox)TIDE_.
        intensity_columns: columns holding precursor intensities.
        experiment_column: column holding the experiment (e.g. TMT batch).
            The LFQ experiment names become f"{intensity_column} {experiment}".
    """
    logger.info("Collecting precursors from precursor table per protein group")

    precursors = filter_for_valid_precursors(
        precursors[REQUIRED_COLUMNS + [experiment_column] + intensity_columns],
        peptide_to_protein_map,
        protein_groups,
    )

    for protein_group_idx, precursor_df in precursors.groupby("protein_group_idx"):
        protein_group_results[protein_group_idx].precursorQuants = _ListLikeIterable(
            _precursor_quant_generator,
            precursor_df,
            intensity_columns,
            experiment_column,
        )

    experiments = [
        f"{intensity_column} {experiment}"
        for intensity_column in intensity_columns
        for experiment in precursors[experiment_column].unique()
    ]
    if len(experiments) > 0:
        protein_group_results.experiments = sorted(experiments)

    return protein_group_results


def filter_for_valid_precursors(
    precursors: pd.DataFrame,
    peptide_to_protein_map: digest.PeptideToProteinMap,
    protein_groups: pg.ProteinGroups,
) -> pd.DataFrame:
    """Removes precursors that do not uniquely map to a single protein group and
    adds the index of that protein group as the "protein_group_idx" column.

    Does not modify the input dataframe.
    """
    proteins = precursors["Modified sequence"].apply(
        lambda x: digest.get_proteins(
            peptide_to_protein_map, helpers.remove_modifications(x[1:-1])
        )
    )

    missing_peptides_in_fasta = (proteins.apply(len) == 0).sum()
    if missing_peptides_in_fasta > 0:
        logger.info(
            f"Skipping {missing_peptides_in_fasta} precursors not present in the fasta file"
        )

    protein_group_idxs = (
        proteins[proteins.apply(len) > 0]
        .apply(helpers.remove_decoy_proteins_from_target_peptides)
        .apply(protein_groups.get_protein_group_idxs)
    )
    protein_group_idxs = protein_group_idxs[
        ~protein_group_idxs.apply(helpers.is_missing_in_protein_groups)
        & ~protein_group_idxs.apply(helpers.is_shared_peptide)
    ]

    precursors = precursors.loc[protein_group_idxs.index].copy()
    precursors["protein_group_idx"] = protein_group_idxs.apply(lambda x: next(iter(x)))
    return precursors


class _ListLikeIterable:
    """Generator that resets itself after finishing, replicating a list iterable."""

    def __init__(self, generator_func, *args):
        self.generator_func = generator_func
        self.args = args

    def __iter__(self):
        return self.generator_func(*self.args)


def _precursor_quant_generator(
    precursor_df: pd.DataFrame, intensity_columns: List[str], experiment_column: str
):
    info_columns = REQUIRED_COLUMNS + [experiment_column]
    # itertuples(name=None) is much faster than iterrows and allows arbitrary column names
    for row in precursor_df[info_columns + intensity_columns].itertuples(
        index=False, name=None
    ):
        peptide, charge, fraction, post_err_prob, evidence_id, experiment = row[:6]
        for intensity_column, intensity in zip(intensity_columns, row[6:]):
            if intensity <= 0.0 or np.isnan(intensity):
                continue

            yield PrecursorQuant(
                peptide,
                charge,
                f"{intensity_column} {experiment}",
                fraction,
                intensity,
                post_err_prob,
                None,
                None,
                evidence_id,
            )
