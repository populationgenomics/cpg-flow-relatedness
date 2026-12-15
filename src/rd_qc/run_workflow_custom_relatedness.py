"""
Entry point for the custom family relatedness workflow: somalier relate on each input cohort's SGs.

Each cohort in workflow.input_cohorts is one comparison. Results go to the seqr web bucket.
"""

from argparse import ArgumentParser

from rd_qc.custom_relatedness_stages import CustomFamilyRelatedness

from cpg_flow.workflow import run_workflow


def cli_main() -> None:
    """
    CLI entrypoint - starts up the custom family relatedness workflow
    """
    parser = ArgumentParser()
    parser.add_argument('--dry_run', action='store_true', help='Dry run')
    args = parser.parse_args()

    run_workflow(name='custom_family_relatedness', stages=[CustomFamilyRelatedness], dry_run=args.dry_run)


if __name__ == '__main__':
    cli_main()
