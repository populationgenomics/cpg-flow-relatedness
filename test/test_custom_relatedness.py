"""Tests for the custom family relatedness PED builder and pair summary (no metamist or network required)."""

from rd_qc.scripts.summarise_custom_relatedness import summarise_pairs
from rd_qc.utils import build_cohort_ped_content

# Two projects that both have a family called FAM1. Project A's family is a trio; project B's has a single proband.
_PEDIGREES = {
    'project-a': [
        {
            'family_id': 'FAM1',
            'individual_id': 'A_DAD',
            'paternal_id': None,
            'maternal_id': None,
            'sex': 1,
            'affected': 1,
        },
        {
            'family_id': 'FAM1',
            'individual_id': 'A_MUM',
            'paternal_id': None,
            'maternal_id': None,
            'sex': 2,
            'affected': 1,
        },
        {
            'family_id': 'FAM1',
            'individual_id': 'A_KID',
            'paternal_id': 'A_DAD',
            'maternal_id': 'A_MUM',
            'sex': 1,
            'affected': 2,
        },
        # a family with nobody in the cohort, which must be left out
        {
            'family_id': 'FAM2',
            'individual_id': 'A_OTHER',
            'paternal_id': None,
            'maternal_id': None,
            'sex': 2,
            'affected': 1,
        },
    ],
    'project-b': [
        {
            'family_id': 'FAM1',
            'individual_id': 'B_KID',
            'paternal_id': None,
            'maternal_id': None,
            'sex': 2,
            'affected': 2,
        },
    ],
}


def _ped_rows(monkeypatch, sgs_by_participant_by_project: dict) -> list[list[str]]:
    monkeypatch.setattr('rd_qc.utils.get_project_pedigree', lambda project: _PEDIGREES[project])
    content = build_cohort_ped_content(sgs_by_participant_by_project)
    return [line.split('\t') for line in content.strip().split('\n')]


def test_cohort_ped_keeps_same_named_families_from_different_projects_apart(monkeypatch):
    rows = _ped_rows(
        monkeypatch,
        {'project-a': {'A_KID': ['CPG3']}, 'project-b': {'B_KID': ['CPG9']}},
    )

    families = {row[0] for row in rows}
    assert families == {'project-a:FAM1', 'project-b:FAM1'}


def test_cohort_ped_only_includes_the_cohorts_families(monkeypatch):
    rows = _ped_rows(monkeypatch, {'project-a': {'A_KID': ['CPG3']}})

    assert 'project-a:FAM2' not in {row[0] for row in rows}


def test_cohort_ped_maps_sequenced_individuals_and_parents_to_sg_ids(monkeypatch):
    rows = _ped_rows(
        monkeypatch,
        {'project-a': {'A_KID': ['CPG3'], 'A_DAD': ['CPG1']}},
    )
    by_individual = {row[1]: row for row in rows}

    # the sequenced child and father appear as their SGs; the unsequenced mother keeps a project-prefixed ID
    assert set(by_individual) == {'CPG1', 'project-a:A_MUM', 'CPG3'}
    assert by_individual['CPG3'][2:4] == ['CPG1', 'project-a:A_MUM']


def test_cohort_ped_gives_a_participant_one_row_per_sg(monkeypatch):
    rows = _ped_rows(monkeypatch, {'project-a': {'A_KID': ['CPG3', 'CPG4']}})

    assert [row[1] for row in rows if row[1].startswith('CPG')] == ['CPG3', 'CPG4']


_PED = """\
project-a:FAM1\tCPG1\t0\t0\t1\t1
project-a:FAM1\tCPG2\t0\t0\t2\t1
project-a:FAM1\tCPG3\tCPG1\tCPG2\t1\t2
"""

_PAIRS_HEADER = '#sample_a\tsample_b\trelatedness\tibs0\tibs2\tn\n'


def test_summary_records_expected_and_inferred_relationship_per_pair(tmp_path):
    ped = tmp_path / 'cohort.expected.ped'
    ped.write_text(_PED)
    pairs = tmp_path / 'cohort.pairs.tsv'
    pairs.write_text(
        _PAIRS_HEADER
        # father and child: parent-child, as the PED expects
        + 'CPG3\tCPG1\t0.5\t0\t4000\t10000\n'
        # father and mother: related, though the PED has them as co-parents
        + 'CPG1\tCPG2\t0.5\t50\t3000\t10000\n'
        # a sample the PED doesn't know about
        + 'CPG1\tCPG9\t0.0\t2000\t1000\t10000\n'
    )

    summary = {(entry['sg_id_1'], entry['sg_id_2']): entry for entry in summarise_pairs(str(pairs), str(ped))}

    assert summary['CPG1', 'CPG3']['expected_relationship'] == 'parent-child'
    assert summary['CPG1', 'CPG3']['inferred_degree'] == 'parent-child'
    assert summary['CPG1', 'CPG3']['verdict'] == 'ok'

    assert summary['CPG1', 'CPG2']['expected_relationship'] == 'mom-dad'
    assert summary['CPG1', 'CPG2']['verdict'] == 'conflict'

    assert summary['CPG1', 'CPG9']['expected_relationship'] == 'unknown'
    assert summary['CPG1', 'CPG9']['family_2'] is None
