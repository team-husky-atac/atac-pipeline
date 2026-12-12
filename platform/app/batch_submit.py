"""
AWS Batch submission for a run (ATAC-56, step 2).

STATUS (Dec 9): AWS credentials confirmed (atac-meghana), Batch queue
and job definition (atac-pipeline:5) verified working. submit_run() now
submits real jobs via boto3, using the parameters= argument so the
Ref::samplesheet/outdir/workdir placeholders in the job definition's
command actually get filled in (environment variables do not reach
those). The form calls submit_run() directly now.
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
    client = boto3.client("batch", region_name="us-east-2")
    parameters = {
        "samplesheet": s3_input_path,
        "outdir": s3_output_path,
        "workdir": "/tmp/work",
    }
    parameters.update({k: str(v) for k, v in (settings or {}).items()})
    response = client.submit_job(
        jobName=f"atac-run-{run_id}",
        jobQueue=JOB_QUEUE,
        jobDefinition=job_definition_arn,
        parameters=parameters,
    )
    return response["jobId"]
