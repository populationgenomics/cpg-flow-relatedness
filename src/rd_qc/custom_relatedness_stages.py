"""
Stages for the custom family relatedness workflow: somalier relate on hand-picked SGs, one metamist cohort per
comparison, across projects if needed.

Run with run_workflow_custom_relatedness, with each comparison's cohort in workflow.input_cohorts. Results go to the
seqr web bucket and are registered in seqr; nothing is written to SG meta and nothing is sent to Slack.
"""

from loguru import logger

from rd_qc.jobs import relate
from rd_qc.utils import build_cohort_ped_content, get_project_sgs_and_fingerprints

from cpg_flow import stage, targets
from cpg_utils import Path, config, to_path

_MIN_SGS_TO_COMPARE = 2


@stage.stage()
class CustomFamilyRelatedness(stage.CohortStage):
    """
    Runs somalier relate on every SG in the cohort against a PED of their families, summarises each pair against
    the PED, and registers the results as one web analysis in seqr attached to the cohort.

    The cohort is the comparison: its SGs can come from several projects. Each SG's fingerprint and family come from
    its own project. SGs without a fingerprint are reported and left out.
    """

    def expected_outputs(self, cohort: targets.Cohort) -> dict[str, Path]:
        """One folder per cohort in the seqr web bucket: somalier's outputs, the PED, the summary and MultiQC report."""
        prefix = (
            to_path(config.config_retrieve(['storage', 'seqr', 'web']))
            / 'somalier_custom_relatedness'
            / cohort.id
            / cohort.id
        )
        return {
            'html': to_path(f'{prefix}.html'),
            'samples': to_path(f'{prefix}.samples.tsv'),
            'pairs': to_path(f'{prefix}.pairs.tsv'),
            'expected_ped': to_path(f'{prefix}.expected.ped'),
            'summary': to_path(f'{prefix}.summary.json'),
            'multiqc': to_path(f'{prefix}.multiqc.html'),
        }

    def queue_jobs(self, cohort: targets.Cohort, inputs: stage.StageInput) -> stage.StageOutput:  # noqa: ARG002
        outputs = self.expected_outputs(cohort)

        somalier_paths: dict[str, str] = {}
        sample_names: dict[str, str] = {}
        sgs_by_participant_by_project: dict[str, dict[str, list[str]]] = {}
        without_fingerprint = []
        for sg in cohort.get_sequencing_groups():
            project = config.dataset_for_access_level(sg.dataset.name)
            info = get_project_sgs_and_fingerprints(project).by_sg.get(sg.id)
            if info is None or info.somalier_path is None:
                without_fingerprint.append(sg.id)
                continue
            somalier_paths[sg.id] = str(info.somalier_path)
            sample_names[sg.id] = f'{sg.id}|{info.participant_external_id}'
            sgs_by_participant = sgs_by_participant_by_project.setdefault(project, {})
            sgs_by_participant.setdefault(info.participant_external_id, []).append(sg.id)

        if without_fingerprint:
            logger.warning(
                f'{cohort.id}: {len(without_fingerprint)} SG(s) have no somalier fingerprint and are left out: '
                f'{", ".join(sorted(without_fingerprint))}'
            )
        if len(somalier_paths) < _MIN_SGS_TO_COMPARE:
            return self.make_outputs(
                cohort,
                error_msg=f'{cohort.id}: fewer than {_MIN_SGS_TO_COMPARE} SGs with a fingerprint, nothing to compare',
            )

        # Build the PED and write it to GCS at orchestration time, as the pedigree check does
        with outputs['expected_ped'].open('w') as f:
            f.write(build_cohort_ped_content(sgs_by_participant_by_project))

        jobs = relate.custom_relatedness_jobs(
            cohort_id=cohort.id,
            somalier_paths=somalier_paths,
            sample_names=sample_names,
            outputs=outputs,
            job_attrs=self.get_job_attrs(cohort),
        )
        return self.make_outputs(cohort, data=outputs, jobs=jobs)
