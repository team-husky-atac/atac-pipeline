"""
AWS Batch submission for a run (ATAC-56, step 2).

STATUS (Dec 8): Meghana has no local AWS credentials configured
(`aws sts get-caller-identity` -> NoCredentials), same bucket as Jeremy's
access issue flagged in the professor's Sprint 2 email. Real submission
via boto3 is implemented below behind submit_run(), but until credentials
are sorted for someone on the team, the form calls submit_run_stub()
instead so the Dec 11 demo (form -> DB row -> results page) still works
end-to-end. Swap the call in new_run_form.py once AWS access is confirmed.
"""

import uuid
import boto3


JOB_QUEUE = "atac-queue"
JOB_DEFINITION_NAME = "atac-pipeline"  # use revision >=4 -- earlier revisions lack the job role, can't reach S3


def submit_run_stub(run_id, job_definition_arn, s3_input_path, s3_output_path, settings):
    """
    Fakes a Batch job submission so the New run form -> DB -> results page
    flow can be demoed without live AWS Batch access. Returns a fake
    batch_job_id in the same shape AWS would (a UUID), with status RUNNING.
    """
    fake_job_id = str(uuid.uuid4())
    return fake_job_id


def submit_run(run_id, job_definition_arn, s3_input_path, s3_output_path, settings):
    """
    Real AWS Batch submission. Requires working AWS credentials
    (aws sts get-caller-identity must succeed) and a valid job_definition_arn
    for the run's pipeline version. Not yet exercised against the real
    Batch queue -- test this as soon as someone on the team has working
    AWS access.
    """
    client = boto3.client("batch")

    env_overrides = [{"name": k.upper(), "value": str(v)} for k, v in settings.items()]
    env_overrides += [
        {"name": "S3_INPUT_PATH", "value": s3_input_path},
        {"name": "S3_OUTPUT_PATH", "value": s3_output_path},
        {"name": "RUN_ID", "value": str(run_id)},
    ]

    response = client.submit_job(
        jobName=f"atac-run-{run_id}",
        jobQueue=JOB_QUEUE,
        jobDefinition=job_definition_arn,
        containerOverrides={"environment": env_overrides},
    )
    return response["jobId"]
