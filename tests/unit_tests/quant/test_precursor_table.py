import numpy as np
import pandas as pd
import pytest

from picked_group_fdr.results import ProteinGroupResult, ProteinGroupResults
from picked_group_fdr.protein_groups import ProteinGroups
from picked_group_fdr.quant import precursor_table
from picked_group_fdr import quantification

INTENSITY_COLUMNS = [f"Reporter intensity corrected {i}" for i in range(1, 4)]


@pytest.fixture
def precursors():
    return pd.DataFrame(
        {
            "Modified sequence": ["_PEPTIDE1_", "_PEPTIDE2_", "_PEPTIDE3_"],
            "Charge": [2, 3, 2],
            "Batch": ["A", "A", "B"],
            "Fraction": [1, 2, 1],
            "PEP": [0.01, 0.02, 0.03],
            "id": [101, 102, 103],
            "Reporter intensity corrected 1": [100.0, 200.0, np.nan],
            "Reporter intensity corrected 2": [50.0, 0.0, 300.0],
            "Reporter intensity corrected 3": [50.0, np.nan, 300.0],
        }
    )


def test_add_precursor_quants(precursors):
    peptide_to_protein_map = {
        "PEPTIDE1": {"P12345"},
        "PEPTIDE2": {"P67890"},
        "PEPTIDE3": set(),
    }
    protein_groups = ProteinGroups([["P12345"], ["P67890"]])
    protein_groups.create_index()
    protein_group_results = ProteinGroupResults(
        [ProteinGroupResult("P12345"), ProteinGroupResult("P67890")]
    )
    input_df = precursors.copy()

    result = precursor_table.add_precursor_quants(
        precursors,
        INTENSITY_COLUMNS,
        "Batch",
        protein_groups,
        protein_group_results,
        peptide_to_protein_map,
    )

    pd.testing.assert_frame_equal(precursors, input_df)  # input left untouched

    precursor_quants = list(result[0].precursorQuants)
    assert len(precursor_quants) == 3
    assert list(result[0].precursorQuants) == precursor_quants  # re-iterable
    assert precursor_quants[0].experiment == "Reporter intensity corrected 1 A"
    assert precursor_quants[0].peptide == "_PEPTIDE1_"
    assert precursor_quants[0].evidence_id == 101

    # zero and NaN intensities are skipped
    assert len(list(result[1].precursorQuants)) == 1

    # PEPTIDE3 is not in the fasta, so batch B does not appear
    assert result.experiments == [
        "Reporter intensity corrected 1 A",
        "Reporter intensity corrected 2 A",
        "Reporter intensity corrected 3 A",
    ]


def test_quantify_precursor_table(tmp_path, precursors):
    fasta_file = tmp_path / "db.fasta"
    fasta_file.write_text(
        ">sp|P1|A_HUMAN Prot A OS=Homo sapiens GN=GENEA\n"
        "PEPTIDERLLLLLLLKSAMPLERWWWWWWK\n"
        ">sp|P2|B_HUMAN Prot B OS=Homo sapiens GN=GENEB\n"
        "MCCCCCCKDDDDDDDKEEEEEEER\n"
    )
    protein_groups_file = tmp_path / "proteinGroups.txt"
    pd.DataFrame(
        {
            "Protein IDs": ["GENEA", "GENEB"],
            "Majority protein IDs": ["GENEA", "GENEB"],
            "Peptide counts (unique)": ["3", "2"],
            "Number of proteins": [1, 1],
            "Score": [10, 5],
            "Q-value": [0.0, 0.0],
        }
    ).to_csv(protein_groups_file, sep="\t", index=False)

    peptides = ["_LLLLLLLK_", "_PEPTIDER_", "_SAMPLER_", "_CCCCCCK_", "_DDDDDDDK_"]
    precursors = pd.DataFrame(
        [
            {
                "Modified sequence": peptide,
                "Charge": 2,
                "Batch": batch,
                "Fraction": 1,
                "PEP": 0.001,
                "id": i,
                **{c: 1000.0 * (i + 1) * j for j, c in enumerate(INTENSITY_COLUMNS, 1)},
            }
            for batch in ["B1", "B2"]
            for i, peptide in enumerate(peptides)
        ]
    )
    output_file = tmp_path / "proteinGroups_with_quant.txt"

    quantification.quantify_precursor_table(
        str(protein_groups_file),
        str(fasta_file),
        str(output_file),
        precursors,
        INTENSITY_COLUMNS,
        "Batch",
        gene_level=True,
    )

    out = pd.read_csv(output_file, sep="\t")
    lfq_columns = [c for c in out.columns if c.startswith("LFQ Intensity")]
    assert len(lfq_columns) == 6  # 3 channels x 2 batches
    assert (out[lfq_columns] > 0).all().all()
    assert list(out["Gene names"]) == ["GENEA", "GENEB"]


def test_add_precursor_quants_skips_proteins_missing_in_protein_groups(precursors):
    # PEPTIDE3 maps to a protein without a protein group, e.g. lost the picked
    # competition; it must not end up in the last protein group (index -1)
    peptide_to_protein_map = {
        "PEPTIDE1": {"P12345"},
        "PEPTIDE2": {"P67890"},
        "PEPTIDE3": {"P_MISSING"},
    }
    protein_groups = ProteinGroups([["P12345"], ["P67890"]])
    protein_groups.create_index()
    protein_group_results = ProteinGroupResults(
        [ProteinGroupResult("P12345"), ProteinGroupResult("P67890")]
    )

    result = precursor_table.add_precursor_quants(
        precursors,
        INTENSITY_COLUMNS,
        "Batch",
        protein_groups,
        protein_group_results,
        peptide_to_protein_map,
    )

    assert [pq.peptide for pq in result[1].precursorQuants] == ["_PEPTIDE2_"]
    assert all(not e.endswith(" B") for e in result.experiments)
