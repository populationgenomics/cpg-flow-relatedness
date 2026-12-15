"""
Summarise a custom relatedness cohort's somalier relate results against its PED, then register them in Metamist.

For each pair somalier compared, records the relationship the PED expects, the degree the measurement supports, and
whether they agree, using the same functions as the pedigree check (`infer_degree`, `relatedness_verdict`). Unlike
the pedigree check, nothing is written to SG meta and nothing is sent to Slack.

The result is registered as one `web` analysis in seqr, attached to the cohort: somalier's HTML report is the primary
output, and the samples/pairs TSVs, the PED, the summary and the MultiQC report are secondary files.
"""

import contextlib
import json
from argparse import ArgumentParser
from typing import Any

import pandas as pd
from loguru import logger
from peddy import Ped

from rd_qc.utils import current_sequencing_level, infer_degree, refine_expected_relationship, relatedness_verdict

from cpg_utils import config, to_path
from cpg_utils.metamist_registration import create_new

STAGE_NAME = 'CustomFamilyRelatedness'


def summarise_pairs(somalier_pairs: str, expected_ped: str) -> list[dict[str, Any]]:
    """Per pair: the families, expected relationship, inferred degree, verdict, and somalier's measurements."""
    pairs_df = pd.read_csv(somalier_pairs, sep='\t')
    with contextlib.redirect_stderr(None), contextlib.redirect_stdout(None):
        ped = Ped(expected_ped)
    ped_sample_by_id = {sample.sample_id: sample for sample in ped.samples()}

    summary = []
    for _, row in pairs_df.iterrows():
        sg_id_1, sg_id_2 = sorted([row['#sample_a'], row['sample_b']])
        sample_1, sample_2 = ped_sample_by_id.get(sg_id_1), ped_sample_by_id.get(sg_id_2)
        if sample_1 and sample_2:
            with contextlib.redirect_stderr(None), contextlib.redirect_stdout(None):
                expected = refine_expected_relationship(
                    ped.relation(sample_1, sample_2), sample_1.family_id, sample_2.family_id
                )
        else:
            expected = 'unknown'
        inferred = infer_degree(row['relatedness'], row['ibs0'], row['n'])
        summary.append(
            {
                'sg_id_1': sg_id_1,
                'sg_id_2': sg_id_2,
                'family_1': sample_1.family_id if sample_1 else None,
                'family_2': sample_2.family_id if sample_2 else None,
                'expected_relationship': expected,
                'inferred_degree': inferred,
                'verdict': relatedness_verdict(expected, inferred),
                'relatedness': float(row['relatedness']),
                'ibs0': int(row['ibs0']),
                'ibs2': int(row['ibs2']),
                'n': int(row['n']),
            }
        )
    return summary


def main(
    cohort_id: str,
    somalier_pairs: str,
    expected_ped: str,
    output_summary: str,
    html: str,
    samples: str,
    pairs: str,
    expected_ped_path: str,
    multiqc: str,
) -> None:
    """Write the summary, then register the cohort's results as one web analysis in seqr."""
    summary = summarise_pairs(somalier_pairs, expected_ped)
    with to_path(output_summary).open('w') as f:
        json.dump({'cohort_id': cohort_id, 'pairs': summary}, f, indent=2)
    logger.info(f'{cohort_id}: wrote summary of {len(summary)} pairs to {output_summary}')

    seq_type, seq_tech = current_sequencing_level()
    create_new(
        project=config.dataset_for_access_level('seqr'),
        output=html,
        analysis_type='web',
        cohorts=[cohort_id],
        meta={
            'stage': STAGE_NAME,
            'tool': 'somalier',
            'sequencing_type': seq_type,
            'sequencing_technology': seq_tech,
        },
        secondary={
            'samples': samples,
            'pairs': pairs,
            'expected_ped': expected_ped_path,
            'summary': output_summary,
            'multiqc': multiqc,
        },
    )
    logger.info(f'{cohort_id}: registered web analysis for {html}')


if __name__ == '__main__':
    parser = ArgumentParser(description='Summarise and register a custom relatedness cohort')
    parser.add_argument('--cohort-id', required=True, help='The cohort compared')
    parser.add_argument('--somalier-pairs', required=True, help="somalier relate's pairs TSV")
    parser.add_argument('--expected-ped', required=True, help='The PED the cohort was compared against')
    parser.add_argument('--output-summary', required=True, help='Where to write the summary JSON')
    parser.add_argument('--html', required=True, help="Path of somalier's HTML report: the analysis's primary output")
    parser.add_argument('--samples', required=True, help='Path of the samples TSV: a secondary file')
    parser.add_argument('--pairs', required=True, help='Path of the pairs TSV: a secondary file')
    parser.add_argument('--expected-ped-path', required=True, help='Path of the PED: a secondary file')
    parser.add_argument('--multiqc', required=True, help='Path of the MultiQC report: a secondary file')
    args = parser.parse_args()
    main(
        cohort_id=args.cohort_id,
        somalier_pairs=args.somalier_pairs,
        expected_ped=args.expected_ped,
        output_summary=args.output_summary,
        html=args.html,
        samples=args.samples,
        pairs=args.pairs,
        expected_ped_path=args.expected_ped_path,
        multiqc=args.multiqc,
    )
